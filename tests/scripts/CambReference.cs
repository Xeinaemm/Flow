// Optional validation bindings for the independent CAMB shared library.
// One native library per process. None of these types are linked into Flow.
using System;
using System.Collections;
using System.IO;
using System.Runtime.InteropServices;

public static class CambReference
{
    private const string Library = "Flow.CAMB.Reference";
    private static IntPtr module;
    private static string loadedPath;
    private static IDictionary parameters, results, reionization, field, early, sampling;

    public static int TransferFields { get; private set; }

    // CAMB_TimeEvolution appends a, eta*k, H, growth, four radiation
    // moments and three scalar sources after all matter transfer fields.
    private const int EvolutionVariables = 8, ScalarSources = 3;
    public static int EvolutionWidth => TransferFields + EvolutionVariables + ScalarSources;
    public static int[] EvolutionColumns => new[] {
        TransferFields, TransferFields + 2, 1, 2, 6, 8, 9, TransferFields + 3,
        EvolutionWidth - 3, EvolutionWidth - 2, EvolutionWidth - 1
    };

    // Resolve only the library whose hash was checked before export.
    // Avoid embedding a path or a user-supplied value in compiled source.
    public static void Load(string path, IDictionary metadata)
    {
        if (module != IntPtr.Zero)
        {
            var comparison = OperatingSystem.IsWindows() ? StringComparison.OrdinalIgnoreCase : StringComparison.Ordinal;
            if (!String.Equals(path, loadedPath, comparison))
                throw new InvalidOperationException("Run different CAMB libraries in separate PowerShell processes.");
            return;
        }
        if (!Path.IsPathFullyQualified(path) || IntPtr.Size != 8)
            throw new ArgumentException("Expected an absolute path to the x64 CAMB library.");
        TransferFields = Convert.ToInt32(metadata["transfer_fields"]);
        if (TransferFields != 15)
            throw new InvalidDataException("Unknown CAMB matter transfer layout. Rebuild the reference.");
        parameters = (IDictionary)metadata["layout"];
        results = (IDictionary)metadata["data"];
        sampling = (IDictionary)metadata["sampling"];
        reionization = (IDictionary)metadata["reionization"];
        field = (IDictionary)metadata["quintessence"];
        early = (IDictionary)metadata["early"];
        module = NativeLibrary.Load(path);
        loadedPath = path;
        NativeLibrary.SetDllImportResolver(typeof(CambReference).Assembly,
            (name, assembly, searchPath) => name == Library ? module : IntPtr.Zero);
        Sizes(out int obj, out int array, out int objects);
        if (obj != Marshal.SizeOf<Instance>() || array != Marshal.SizeOf<ArrayDescriptor>() || objects != array)
            throw new InvalidDataException("Unexpected GNU Fortran object or array descriptor size.");
    }

    // The reference is binary64. Round-trip its values without depending on
    // either the machine's decimal separator or the PowerShell string cast.
    public static string Row(double[] values)
    {
        if (values.Length == 0) throw new InvalidDataException("Empty CAMB row.");
        var text = new string[values.Length];
        for (int i = 0; i < values.Length; ++i)
        {
            if (!Double.IsFinite(values[i])) throw new InvalidDataException("Nonfinite CAMB value.");
            text[i] = values[i].ToString("R", System.Globalization.CultureInfo.InvariantCulture);
        }
        return String.Join(" ", text);
    }

    public static string ErrorMessage()
    {
        const int MessageLength = 1024; // config.f90, global_error_message
        var address = NativeLibrary.GetExport(module, "__config_MOD_global_error_message");
        return Marshal.PtrToStringAnsi(address, MessageLength).TrimEnd(' ', '\0');
    }

    [StructLayout(LayoutKind.Sequential)]
    private struct Matter
    {
        public int N;
        public IntPtr Q, Sigma, V, T;
        public int Ns, Nv, Nf, Nk, Nz;
    }

    // c_ClTransferData includes the CMB index map and window count in CAMB 2.1.
    [StructLayout(LayoutKind.Sequential)]
    private struct Cl
    {
        public int Sources, Nq;
        public IntPtr Q;
        public int Ns, Nl, Nk;
        public IntPtr Data;
        public int Nells;
        public IntPtr Ell;
        public int CmbIndexCount;
        public IntPtr CmbIndex;
        public int WindowSources;
    }

    [StructLayout(LayoutKind.Sequential)]
    private struct Instance { public IntPtr Data, Type; }

    [StructLayout(LayoutKind.Sequential)]
    private struct WindowHeader { public int Kind; public double Bias, Slope; }

    [StructLayout(LayoutKind.Sequential)]
    public struct ArrayDescriptor
    {
        public IntPtr Data, Offset, Type, Attributes, Span, Stride, Lower, Upper;
    }

    // The Fortran objects contain private fields. Use only the member
    // locations measured from the exact sources and compiler of this DLL.
    private static IntPtr Member<T>(IntPtr obj, IDictionary layout, string name) where T : struct
    {
        if (obj == IntPtr.Zero || layout == null || !layout.Contains(name))
            throw new InvalidDataException("Unavailable CAMB field " + name);
        int offset = Convert.ToInt32(layout[name]);
        if (offset < 0 || offset > Convert.ToInt32(layout["size"]) - Marshal.SizeOf<T>())
            throw new InvalidDataException("Invalid offset for CAMB field " + name);
        return obj + offset;
    }

    private static T ReadMember<T>(IntPtr obj, IDictionary layout, string name) where T : struct =>
        Marshal.PtrToStructure<T>(Member<T>(obj, layout, name));

    public static IntPtr ReplaceWindow(IntPtr model, int last, int index)
    {
        var factory = NativeLibrary.GetExport(module, "__sourcewindows_MOD_tsplinedsourcewindow_selfpointer");
        var spline = IntPtr.Zero;
        Allocate(ref spline, ref factory);
        try { return InstallWindow(model, last, index, spline); }
        finally { if (spline != IntPtr.Zero) Free(ref spline, ref factory); }
    }

    private static IntPtr InstallWindow(IntPtr model, int last, int index, IntPtr spline)
    {
        const int Counts = 2, Lensing = 3, WindowCount = 2, DefaultLogSampling = 5000;
        if (spline == IntPtr.Zero || index < 0 || index >= WindowCount ||
            ReadMember<int>(model, parameters, "max_l") != last ||
            ReadMember<int>(model, parameters, "min_l_logl_sampling") != DefaultLogSampling)
            throw new InvalidDataException("Unexpected CAMB window parameters.");
        var windows = Member<ArrayDescriptor>(model, parameters, "sourcewindows");
        if (ArrayData(windows, out IntPtr first) != WindowCount || first == IntPtr.Zero)
            throw new InvalidDataException("Expected two redshift selections.");
        var holder = first + index * Marshal.SizeOf<Instance>();
        Current(holder, out Instance original, out IntPtr data);
        if (data == IntPtr.Zero) throw new InvalidDataException("Uninitialized window.");
        var header = Marshal.PtrToStructure<WindowHeader>(data);
        if (header.Kind != (index == 0 ? Counts : Lensing)) throw new InvalidDataException("Wrong tracer order.");
        Marshal.StructureToPtr(header, spline, false);
        SplinePtr(ref spline, out Instance item);
        Replace(holder, ref item);
        return holder;
    }

    // Copy only the exported scalar values and borrowed array descriptors.
    // Never write a managed image of the entire Fortran object back to CAMB.
    public sealed class Early
    {
        public double n, f, m, theta, zc, fde_zc;
        public int use_zc, npoints;
        public ArrayDescriptor a, phi, phidot, fde;
    }

    public static Early Field(IntPtr model)
    {
        var energy = Member<Instance>(model, parameters, "darkenergy");
        IntPtr empty = IntPtr.Zero;
        Identify(ref empty, out Instance expected);
        Current(energy, out Instance actual, out IntPtr data);
        if (expected.Type == IntPtr.Zero || actual.Type != expected.Type || data == IntPtr.Zero)
            throw new InvalidDataException("Expected a TEarlyQuintessence model.");
        return ReadField(data);
    }

    private static Early ReadField(IntPtr ptr) => new Early {
        a = ReadMember<ArrayDescriptor>(ptr, field, "sampled_a"),
        phi = ReadMember<ArrayDescriptor>(ptr, field, "phi_a"),
        phidot = ReadMember<ArrayDescriptor>(ptr, field, "phidot_a"),
        n = ReadMember<double>(ptr, early, "n"),
        f = ReadMember<double>(ptr, early, "f"),
        m = ReadMember<double>(ptr, early, "m"),
        theta = ReadMember<double>(ptr, early, "theta_i"),
        use_zc = ReadMember<int>(ptr, early, "use_zc"),
        zc = ReadMember<double>(ptr, early, "zc"),
        fde_zc = ReadMember<double>(ptr, early, "fde_zc"),
        npoints = ReadMember<int>(ptr, early, "npoints"),
        fde = ReadMember<ArrayDescriptor>(ptr, early, "fde")
    };

    public static double[] CopyValues(ArrayDescriptor descriptor)
    {
        const int MaxSamples = 1000000;
        int n = GetArray(ref descriptor, out IntPtr data);
        if (data == IntPtr.Zero || n <= 0 || n > MaxSamples)
            throw new InvalidDataException("Unexpected quintessence array length " + n);
        return ReadDoubles(data, n);
    }

    public static double[] Evolution(IntPtr data, double[] modes, double[] times)
    {
        int nq = modes.Length, nt = times.Length, width = EvolutionWidth, custom = 0;
        var values = new double[checked(nq * nt * width)];
        var function = IntPtr.Zero;
        if (Evolve(data, ref nq, modes, ref nt, times, ref width, values, ref custom, ref function) != 0)
            throw new InvalidOperationException("CAMB time evolution failed. " + ErrorMessage());
        return values;
    }

    // The DLL owns all Fortran objects. Release data before the parameters it
    // references, including when a native calculation or a file write fails.
    public sealed class Model : IDisposable
    {
        private IntPtr modelFactory, dataFactory, model, data;
        public IntPtr Parameters => model;
        public IntPtr Data => data;

        public Model(string ini)
        {
            modelFactory = NativeLibrary.GetExport(module, "__model_MOD_cambparams_selfpointer");
            dataFactory = NativeLibrary.GetExport(module, "__results_MOD_cambdata_selfpointer");
            try
            {
                Allocate(ref model, ref modelFactory);
                Allocate(ref data, ref dataFactory);
                int length = ini.Length;
                if (model == IntPtr.Zero || data == IntPtr.Zero || ReadIni(model, ini, ref length, length) != 1)
                    throw new InvalidDataException("Cannot read " + ini + ". " + ErrorMessage());
            }
            catch
            {
                Dispose();
                throw;
            }
        }

        // Match Flow's non-relativistic density convention. Calling CAMB's
        // hierarchy setter keeps the mass partition and heating independent.
        public void SetHierarchy(int hierarchy, int species, double activeMass, double sterileMass, double nnu)
        {
            const double MassFactor = 94.06410581217614; // constants.f90, neutrino_mass_fac at 2.7255 K
            double standard = 3.044;
            double sterile = sterileMass / MassFactor;
            double total = activeMass / MassFactor * Math.Pow(standard / 3, 0.75) + sterile;
            ParameterPtr(ref model, out Instance self);
            SetNeutrinoHierarchy(ref self, ref total, ref sterile, ref nnu, ref hierarchy, ref species, ref standard);
        }

        public void Calculate(bool backgroundOnly)
        {
            int transferOnly = 0, timeOnly = 0;
            int code = backgroundOnly ? Background(data, model) : Compute(data, model, ref transferOnly, ref timeOnly);
            if (code != 0) throw new InvalidOperationException("CAMB status " + code + ". " + ErrorMessage());
        }

        // CAMB releases the sparse source grid after computing spectra.
        // Copy it from an independent time-source-only calculation.
        public double[] SourceModes()
        {
            int transferOnly = 0, timeOnly = 1;
            int code = Compute(data, model, ref transferOnly, ref timeOnly);
            if (code != 0) throw new InvalidOperationException("CAMB status " + code + ". " + ErrorMessage());
            var sources = ReadMember<IntPtr>(data, results, "scalartimesources");
            return Axis(Member<int>(sources, (IDictionary)sampling["source"], "evolve_q"), "points");
        }

        public double[] SourceTimes() => Axis(Member<int>(data, results, "timesteps"), "points");

        public double[] ModeWeights()
        {
            var spectra = Member<int>(data, results, "cldata");
            var transfer = Member<int>(spectra, (IDictionary)sampling["spectra"], "ctransscal");
            return Axis(Member<int>(transfer, (IDictionary)sampling["transfer"], "q"), "dpoints");
        }

        private static double[] Axis(IntPtr range, string name)
        {
            const int MaxSamples = 1000000;
            var layout = (IDictionary)sampling["ranges"];
            int n = ReadMember<int>(range, layout, "npoints");
            var axis = ReadMember<ArrayDescriptor>(range, layout, name);
            if (n < 2 || n > MaxSamples || axis.Stride != (IntPtr)1 ||
                axis.Upper.ToInt64() - axis.Lower.ToInt64() + 1 < n)
                throw new InvalidDataException("Invalid CAMB grid " + name);
            return ReadDoubles(axis.Data, n);
        }

        public void Dispose()
        {
            if (data != IntPtr.Zero) Free(ref data, ref dataFactory);
            if (model != IntPtr.Zero) Free(ref model, ref modelFactory);
            data = model = IntPtr.Zero;
        }
    }

    public static void Run(string ini)
    {
        int length = ini.Length;
        if (RunIni(ini, ref length, length) != 1)
            throw new InvalidOperationException("CAMB file driver failed for " + ini + ". " + ErrorMessage());
    }

    // The global background has no data members. Pass the library's own
    // object and type descriptor as the Fortran CLASS argument.
    public static double[] NeutrinoMoments(double massRatio)
    {
        var background = new Instance {
            Data = NativeLibrary.GetExport(module, "__massivenu_MOD_thermalnubackground"),
            Type = NativeLibrary.GetExport(module, "__massivenu_MOD___vtab_massivenu_Tthermalnubackground")
        };
        NeutrinoDensityPressure(ref background, ref massRatio, out double density, out double pressure);
        double hubble = 1;
        double derivative = NeutrinoDerivative(ref background, ref massRatio, ref hubble);
        double inverse = NeutrinoMass(ref background, ref density);
        return new[] { massRatio, density, pressure, derivative, inverse };
    }

    public static double SphericalBessel(int ell, double x)
    {
        Bessel(ref ell, ref x, out double result);
        return result;
    }

    public static double[] RecombinationEpochs(IntPtr data)
    {
        // results.f90 stores the angle as 100 theta and interleaves the distance.
        const int zStar = 1, rStar = 2, thetaStar = 3, zDrag = 5, rDrag = 6, damping = 7;
        var values = new double[damping + 1];
        IntPtr start = Member<double>(data, results, "thermoderivedparams");
        if (start - data > Convert.ToInt32(results["size"]) - values.Length * sizeof(double))
            throw new InvalidDataException("Invalid CAMB derived-parameter array.");
        Marshal.Copy(start, values, 0, values.Length);
        return new[] { values[zStar], values[zDrag], values[rStar], values[rDrag], values[thetaStar] / 100,
                       values[damping], ReadMember<double>(data, results, "tau0") };
    }

    // The initialized objects are owned by CAMBdata%CP. They can differ
    // from the parameters used to construct the model.
    private static Instance ActiveComponent(IntPtr data, string component)
    {
        IntPtr cp = Member<IntPtr>(data, results, "cp");
        var holder = Member<Instance>(cp, parameters, component);
        Current(holder, out Instance obj, out IntPtr value);
        if (value == IntPtr.Zero || obj.Type == IntPtr.Zero)
            throw new InvalidDataException("Uninitialized CAMB component " + component);
        obj.Data = value;
        return obj;
    }

    public static double[] Reionization(IntPtr data)
    {
        DataPtr(ref data, out Instance state);
        Instance model = ActiveComponent(data, "reion");
        double redshift = ReadMember<double>(model.Data, reionization, "redshift");
        double depth = ReionizationOpticalDepth(ref state);
        if (!(depth > 0) || !(redshift > 0)) throw new InvalidDataException("Invalid reionization result.");
        return new[] { redshift, depth };
    }

    public static double[] SpinResponse(IntPtr data, double z, double matter, double xe)
    {
        // Get21cm_dTs is affine in the spin perturbation. Two evaluations
        // separate the driving term from the positive damping coefficient.
        DataPtr(ref data, out Instance state);
        SetActiveState(ref state);
        double a = 1 / (1 + z), radiation = 2.7255 / a;
        double density = .05, photons = .005, gas = .03, electrons = -.01, velocity = -.02;
        double zero = 0, unit = 1;
        double drive = SpinDerivative(ref a, ref density, ref zero, ref photons, ref gas,
                                      ref matter, ref radiation, ref xe);
        double rate = drive - SpinDerivative(ref a, ref density, ref unit, ref photons, ref gas,
                                             ref matter, ref radiation, ref xe);
        double source = SpinSource(ref a, ref density, ref photons, ref gas, ref electrons,
                                   ref matter, ref radiation, ref xe, ref velocity);
        if (!(rate > 0) || !double.IsFinite(source)) throw new InvalidDataException("Invalid spin response.");
        Instance gasModel = ActiveComponent(data, "recomb");
        double spin = SpinTemperature(ref gasModel, ref a);
        if (!(spin > 0)) throw new InvalidDataException("Invalid spin temperature.");
        return new[] { z, matter, xe, spin, drive, rate, source };
    }

    public static double[] ThermalHistory(IntPtr data, double[] times)
    {
        const int ThermalFields = 9;
        int n = times.Length;
        var values = new double[checked(n * ThermalFields)];
        Thermal(data, ref n, times, values);
        return values;
    }

    private static double[] ReadDoubles(IntPtr array, int count)
    {
        if (array == IntPtr.Zero || count <= 0) throw new InvalidDataException("Empty CAMB array.");
        var values = new double[count];
        Marshal.Copy(array, values, 0, count);
        return values;
    }

    // CAMB numbers transfer columns from 1. Its binary32 matter transfer
    // buffer is field-major within each (epoch, wave number) pair.
    public enum PowerField
    {
        Monopole = 4, VelocityGradient = 5, MatterTemperature = 6, Total = 7,
        ColdBaryon = 8, Velocity = 11, PsiN = 14, PhiN = 15
    }

    public sealed class MatterGrid
    {
        public readonly double[] K, Sigma, Velocity;
        public readonly float[] Transfer;
        public readonly int Epochs, Fields, TransferEpochs;
        private readonly IntPtr data;

        public MatterGrid(IntPtr results)
        {
            const int MaxModes = 20000, MaxEpochs = 256;
            data = results;
            Matter shape = default;
            MatterData(data, ref shape);
            if (shape.N != shape.Nk || shape.N < 1 || shape.N > MaxModes ||
                shape.Nf != TransferFields || shape.Ns != shape.Nv || shape.Ns < 1 ||
                shape.Nz < shape.Ns || shape.Nz > MaxEpochs || shape.T == IntPtr.Zero)
                throw new InvalidDataException("Unexpected CAMB matter transfer dimensions.");
            Epochs = shape.Ns;
            TransferEpochs = shape.Nz;
            Fields = shape.Nf;
            K = ReadDoubles(shape.Q, shape.N);
            Sigma = ReadDoubles(shape.Sigma, Epochs);
            Velocity = ReadDoubles(shape.V, Epochs);
            Transfer = new float[checked(shape.N * Fields * TransferEpochs)];
            Marshal.Copy(shape.T, Transfer, 0, Transfer.Length);
        }

        public double[] Power(PowerField a, PowerField b, bool nonlinear, bool hubbleUnits)
        {
            int first = (int)a, second = (int)b, units = hubbleUnits ? 1 : 0;
            if (first < 1 || first > Fields || second < 1 || second > Fields)
                throw new InvalidDataException("Unknown CAMB matter field.");
            var values = new double[checked(K.Length * Epochs)];
            if (nonlinear) NonlinearPower(data, values, ref first, ref second, ref units);
            else LinearPower(data, values, ref first, ref second, ref units);
            return values;
        }
    }

    public sealed class AngularGrid
    {
        public readonly int[] Ell;
        public readonly double[] K, Values;
        public readonly int Sources;

        public AngularGrid(IntPtr data, int mode, int windows)
        {
            const int MaxMultipoles = 1000, MaxModes = 20000, CmbSources = 3;
            Cl shape = default;
            Transfer(data, ref shape, ref mode);
            if (shape.Ns < 2 || shape.Ns > CmbSources + 2 * windows ||
                shape.Nl != shape.Nells || shape.Nk != shape.Nq ||
                shape.Nk < 2 || shape.Nk > MaxModes || shape.Nl < 2 || shape.Nl > MaxMultipoles ||
                shape.Ell == IntPtr.Zero)
                throw new InvalidDataException("Unexpected CAMB angular transfer dimensions.");
            Sources = shape.Ns;
            K = ReadDoubles(shape.Q, shape.Nk);
            Ell = new int[shape.Nl];
            Marshal.Copy(shape.Ell, Ell, 0, Ell.Length);
            Values = ReadDoubles(shape.Data, checked(Sources * Ell.Length * K.Length));
        }

        public void Save(string file)
        {
            using (var output = new BinaryWriter(File.Create(file)))
            {
                output.Write(Ell.Length);
                output.Write(K.Length);
                foreach (int ell in Ell) output.Write(ell);
                foreach (double k in K) output.Write(k);
                foreach (double value in Values) output.Write(value);
            }
        }

        public int Peak(int order, int source)
        {
            int best = 0;
            int stride = Sources * Ell.Length;
            int offset = order * Sources + source;
            for (int i = 1; i < K.Length; ++i)
                if (Math.Abs(Values[offset + i * stride]) > Math.Abs(Values[offset + best * stride])) best = i;
            return best;
        }
    }

    [DllImport(Library, EntryPoint = "__massivenu_MOD_thermalnubackground_rho_p")]
    private static extern void NeutrinoDensityPressure(ref Instance background, ref double massRatio,
        out double density, out double pressure);
    [DllImport(Library, EntryPoint = "__massivenu_MOD_thermalnubackground_find_nu_mass_for_rho")]
    private static extern double NeutrinoMass(ref Instance background, ref double density);
    [DllImport(Library, EntryPoint = "__massivenu_MOD_thermalnubackground_drho")]
    private static extern double NeutrinoDerivative(ref Instance background, ref double massRatio, ref double hubble);

    [DllImport(Library, EntryPoint = "bjl_external_")]
    private static extern void Bessel(ref int ell, ref double x, out double result);

    // Four Stokes spectra are in microkelvin squared. PP is dimensionless,
    // and TP and EP each carry one temperature factor.
    public sealed class Spectra
    {
        private const int Stokes = 4, Potential = 3, Channels = 8;
        private const double Temperature = 2.7255e6;
        public readonly double[] Plain, Lensed, Lens, Gradients;
        public readonly int Limit;
        public int LensedLimit { get; private set; }

        public Spectra(IntPtr data, int last, bool tensor, bool gradients)
        {
            if (last < 2 || last > 8000) throw new ArgumentOutOfRangeException(nameof(last));
            Limit = last;
            Plain = new double[Stokes * (last + 1)];
            if (tensor) Tensor(data, ref last, Plain);
            else
            {
                Lensed = new double[Plain.Length];
                Lens = new double[Potential * (last + 1)];
                Unlensed(data, ref last, Plain);
                GetLensed(data, ref last, Lensed);
                LensPotential(data, ref last, Lens);
                Scale(Lensed);
                for (int i = 0; i < Lens.Length; ++i)
                    if (i % Potential != 0) Lens[i] *= Temperature;
                LensedLimit = last;
                while (LensedLimit > 0 && Lensed[Stokes * LensedLimit] == 0) --LensedLimit;
                if (gradients)
                {
                    Gradients = new double[Channels * (last + 1)];
                    Gradient(data, ref last, Gradients);
                    Scale(Gradients);
                }
            }
            Scale(Plain);
        }

        private static void Scale(double[] values)
        {
            for (int i = 0; i < values.Length; ++i) values[i] *= Temperature * Temperature;
        }
    }

    [DllImport(Library, EntryPoint = "__model_MOD_cambparams_selfpointer")]
    private static extern void ParameterPtr(ref IntPtr handle, out Instance obj);
    [DllImport(Library, EntryPoint = "__model_MOD_cambparams_setneutrinohierarchy")]
    private static extern void SetNeutrinoHierarchy(ref Instance obj, ref double density, ref double sterile,
        ref double nnu, ref int hierarchy, ref int species, ref double standardNeff);

    // Fortran ownership and class descriptors
    [DllImport(Library, EntryPoint = "__handles_MOD_getallocatablesize")]
    private static extern void Sizes(out int obj, out int array, out int objects);

    [DllImport(Library, EntryPoint = "__handles_MOD_f2003class_new")]
    private static extern void Allocate(ref IntPtr handle, ref IntPtr fn);

    [DllImport(Library, EntryPoint = "__handles_MOD_f2003class_free")]
    private static extern void Free(ref IntPtr handle, ref IntPtr fn);

    [DllImport(Library, EntryPoint = "__handles_MOD_f2003class_getallocatable")]
    private static extern void Current(IntPtr obj, out Instance id, out IntPtr data);

    [DllImport(Library, EntryPoint = "__handles_MOD_f2003class_setallocatable")]
    private static extern void Replace(IntPtr target, ref Instance obj);

    [DllImport(Library, EntryPoint = "__quintessence_MOD_tearlyquintessence_selfpointer")]
    private static extern void Identify(ref IntPtr handle, out Instance id);

    [DllImport(Library, EntryPoint = "__sourcewindows_MOD_tsplinedsourcewindow_selfpointer")]
    private static extern void SplinePtr(ref IntPtr handle, out Instance obj);

    [DllImport(Library, EntryPoint = "__handles_MOD_get_allocatable_1d_array")]
    private static extern int GetArray(ref ArrayDescriptor field, out IntPtr arr);

    [DllImport(Library, EntryPoint = "__handles_MOD_get_allocatable_object_1d_array")]
    private static extern int ArrayData(IntPtr array, out IntPtr first);

    // Model input and evolution
    [DllImport(Library, EntryPoint = "__camb_MOD_camb_readparamfile")]
    private static extern int ReadIni(IntPtr cp, string path, ref int length, long actual);

    [DllImport(Library, EntryPoint = "__camb_MOD_camb_runinifile")]
    private static extern int RunIni(string path, ref int length, long actual);

    [DllImport(Library, EntryPoint = "__handles_MOD_cambdata_calcbackgroundtheory")]
    private static extern int Background(IntPtr data, IntPtr cp);

    [DllImport(Library, EntryPoint = "__handles_MOD_cambdata_gettransfers")]
    private static extern int Compute(IntPtr data, IntPtr cp, ref int transferOnly, ref int timeOnly);

    [DllImport(Library, EntryPoint = "__handles_MOD_camb_timeevolution")]
    private static extern int Evolve(IntPtr data, ref int nq, [In] double[] q, ref int nt,
        [In] double[] times, ref int nv, [Out] double[] values, ref int extra, ref IntPtr ptr);

    [DllImport(Library, EntryPoint = "__results_MOD_cambdata_selfpointer")]
    private static extern void DataPtr(ref IntPtr handle, out Instance obj);
    [DllImport(Library, EntryPoint = "__results_MOD_getreionizationoptdepth")]
    private static extern double ReionizationOpticalDepth(ref Instance obj);
    [DllImport(Library, EntryPoint = "__recombination_MOD_trecfast_ts")]
    private static extern double SpinTemperature(ref Instance obj, ref double a);
    [DllImport(Library, EntryPoint = "__gaugeinterface_MOD_setactivestate")]
    private static extern void SetActiveState(ref Instance obj);
    [DllImport(Library, EntryPoint = "__gaugeinterface_MOD_get21cm_dts")]
    private static extern double SpinDerivative(ref double a, ref double density, ref double spin, ref double photons,
        ref double gas, ref double matter, ref double radiation, ref double xe);
    [DllImport(Library, EntryPoint = "__gaugeinterface_MOD_get21cm_source2")]
    private static extern double SpinSource(ref double a, ref double density, ref double photons, ref double gas,
        ref double electrons, ref double matter, ref double radiation, ref double xe, ref double velocity);

    [DllImport(Library, EntryPoint = "__handles_MOD_getbackgroundthermalevolution")]
    private static extern void Thermal(IntPtr data, ref int nt, [In] double[] times, [Out] double[] outputs);

    // Angular spectra and radial transfer functions
    [DllImport(Library, EntryPoint = "__handles_MOD_camb_setunlensedscalcls")]
    private static extern void Unlensed(IntPtr data, ref int lmax, [Out] double[] cls);

    [DllImport(Library, EntryPoint = "__handles_MOD_camb_setlensedscalcls")]
    private static extern void GetLensed(IntPtr data, ref int lmax, [Out] double[] cls);

    [DllImport(Library, EntryPoint = "__handles_MOD_camb_setlenspotentialcls")]
    private static extern void LensPotential(IntPtr data, ref int lmax, [Out] double[] cls);

    [DllImport(Library, EntryPoint = "__handles_MOD_camb_settensorcls")]
    private static extern void Tensor(IntPtr data, ref int lmax, [Out] double[] cls);

    [DllImport(Library, EntryPoint = "__handles_MOD_camb_setunlensedscalararray")]
    public static extern void Covariance(IntPtr data, ref int lmax, [Out] double[] cls, ref int count);

    [DllImport(Library, EntryPoint = "__lensing_MOD_getflatskycgrads")]
    private static extern void Gradient(IntPtr data, ref int lmax, [Out] double[] cls);

    [DllImport(Library, EntryPoint = "__handles_MOD_cambdata_cltransferdata")]
    private static extern void Transfer(IntPtr data, ref Cl values, ref int mode);

    [DllImport(Library, EntryPoint = "__mathutils_MOD_getthreejs")]
    public static extern void ThreeJs([Out] double[] values, ref int l2, ref int l3, ref int m2, ref int m3);

    // Matter transfer, nonlinear power and redshift selections
    [DllImport(Library, EntryPoint = "__handles_MOD_cambdata_mattertransferdata")]
    private static extern void MatterData(IntPtr data, ref Matter values);

    [DllImport(Library, EntryPoint = "__handles_MOD_cambdata_getlinearmatterpower")]
    private static extern void LinearPower(IntPtr data, [Out] double[] pk, ref int first,
        ref int second, ref int hubbleUnits);

    [DllImport(Library, EntryPoint = "__handles_MOD_cambdata_getnonlinearmatterpower")]
    private static extern void NonlinearPower(IntPtr data, [Out] double[] pk, ref int first,
        ref int second, ref int hubbleUnits);

    [DllImport(Library, EntryPoint = "__handles_MOD_cambdata_getmatterpower")]
    public static extern void RegularPower(IntPtr data, [Out] double[] pk, ref double minimum,
        ref double logStep, ref int n, ref int first, ref int second);

    [DllImport(Library, EntryPoint = "__sourcewindows_MOD_tsplinedsourcewindow_settable")]
    public static extern void Table(IntPtr target, ref int nz, double[] z, double[] w, IntPtr bias);

    [DllImport(Library, EntryPoint = "__sourcewindows_MOD_tsplinedsourcewindow_settable2dbias")]
    public static extern void Grid(IntPtr target, ref int nz, ref int nk, double[] z,
        double[] k, double[] w, double[] bias);
}
