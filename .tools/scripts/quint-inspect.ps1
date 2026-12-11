param([string]$Model='cold')
$ErrorActionPreference='Stop'
$exports=(Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../obj/exports')).Path
Set-Location -LiteralPath $exports
[Environment]::CurrentDirectory=$exports
$env:OMP_NUM_THREADS=$env:OMP_THREAD_LIMIT
$lib=(Resolve-Path ../obj/camb166-reference/camb/cambdll.dll).Path
if ((Get-FileHash $lib).Hash -ne 'DACEC802377123147F336C37218CDF871B293F1DE2B87019C8726B7290082BEF') { throw 'CAMB library' }
Add-Type -TypeDefinition @"
using System;
using System.Runtime.InteropServices;
public class CambTime {
const string Lib = @"$lib";
[DllImport(Lib,EntryPoint="__handles_MOD_f2003class_new")]
public static extern void Allocate(ref IntPtr handle,ref IntPtr fn);
[DllImport(Lib,EntryPoint="__handles_MOD_f2003class_free")]
public static extern void Free(ref IntPtr handle,ref IntPtr fn);
[DllImport(Lib,EntryPoint="__camb_MOD_camb_readparamfile")]
public static extern int Read(IntPtr cp,string path,ref int length,long actual);
[DllImport(Lib,EntryPoint="__handles_MOD_camb_setunlensedscalcls")] 
public static extern void Cl0(IntPtr data,ref int lmax,[Out] double[] cls);
[DllImport(Lib,EntryPoint="__handles_MOD_camb_setlensedscalcls")] 
public static extern void Cl1(IntPtr data,ref int lmax,[Out] double[] cls);
[DllImport(Lib,EntryPoint="__handles_MOD_camb_setlenspotentialcls")] 
public static extern void Cl2(IntPtr data,ref int lmax,[Out] double[] cls);
[StructLayout(LayoutKind.Sequential)] public struct Cl { public int Sources, Nq; public IntPtr Q; public int Ns,Nl,Nk; public IntPtr Data; public int Nells;public IntPtr Ell; }
[DllImport(Lib,EntryPoint="__handles_MOD_cambdata_gettransfers")]
public static extern int Get(IntPtr data,IntPtr cp, ref int transferOnly, ref int timeOnly);
[DllImport(Lib,EntryPoint="__handles_MOD_cambdata_calcbackgroundtheory")]
public static extern int Calc(IntPtr data,IntPtr cp);
[DllImport(Lib,EntryPoint="__handles_MOD_getbackgroundthermalevolution")]
public static extern void Thermal(IntPtr data,ref int nt, [In] double[] times,[Out] double[] outputs);
[DllImport(Lib,EntryPoint="__handles_MOD_camb_timeevolution")]
public static extern int Evolve(IntPtr data,ref int nq,[In] double[] q,ref int nt,[In] double[] times,ref int nv,[Out] double[] values,ref int extra,ref IntPtr ptr);
[DllImport(Lib,EntryPoint="__handles_MOD_getallocatablesize")]
public static extern void Sizes(out int obj,out int array,out int objects);
[DllImport(Lib,EntryPoint="__handles_MOD_f2003class_getallocatable")]
public static extern void GetAllocated(ref FPointer field, out FPointer id, out IntPtr handle);
[DllImport(Lib,EntryPoint="__quintessence_MOD_tearlyquintessence_selfpointer")]
public static extern void Identify(ref IntPtr handle,out FPointer id);
[StructLayout(LayoutKind.Sequential)] public struct FPointer { public IntPtr obj,klass; }
[StructLayout(LayoutKind.Sequential)] public struct FArray { public IntPtr data,offset,dtype0,dtype1,span,stride,lo,hi; }
[StructLayout(LayoutKind.Sequential)] public struct Transfer {
   public int high,accurate; public double kmax; public int logint,redshifts;
   [MarshalAs(UnmanagedType.ByValArray,SizeConst=256)] public double[] z;
}
[StructLayout(LayoutKind.Sequential)] public struct Params {
   public int cls,transfer,scalars,tensors,vectors,derived,allcls,cmb,lensing,doLensing,nl;
   public Transfer T; public int star,drag,minl,maxl,maxt;
   public double maxEtaK,maxEtaTensorK,ombh2,omch2,omk,omnuh2,H0,tcmb,YHe,neff;
   public int massive,states,share;
   [MarshalAs(UnmanagedType.ByValArray,SizeConst=5)] public double[] degeneracies;
   [MarshalAs(UnmanagedType.ByValArray,SizeConst=5)] public double[] fractions;
   [MarshalAs(UnmanagedType.ByValArray,SizeConst=5)] public int[] numbers;
   public FPointer InitPower,Recomb,Reion,DarkEnergy;
}
[StructLayout(LayoutKind.Sequential)] public struct Early {
   public int cosmologicalConstant,nequations,debug;
   public double start,tol;
   public FArray a,phi,phidot;
   public int linear,log;
   public double dloga,da,log_start,max_a_log;
   public FArray ddphi,ddphidot;
   public FPointer state;
   public double n,f,m,theta,lambda;
   public int use_zc; public double zc,fde_zc;
   public int npoints,steps;
   public FArray fde,ddfde;
}
public static IntPtr CheckModel(IntPtr p,bool defaults) {
   int obj,array,objects;
   Sizes(out obj,out array,out objects);
   if(obj!=Marshal.SizeOf<FPointer>() || array!=Marshal.SizeOf<FArray>()) throw new ArgumentException("unexpected sizes "+obj+" "+array);
   Params c=Marshal.PtrToStructure<Params>(p);
   if(c.maxl!=3000 || c.maxEtaK!=18000 || c.H0!=67.4 || c.massive!=1 || c.numbers[0]!=1 || c.DarkEnergy.obj==IntPtr.Zero) throw new ArgumentException("invalid reference profile "+c.maxl+" "+c.H0+" "+c.numbers[0]);
   FPointer expected,actual;
   IntPtr q,empty=IntPtr.Zero;
   Identify(ref empty,out expected);
   if(expected.klass==IntPtr.Zero || expected.klass!=c.DarkEnergy.klass) throw new ArgumentException("wrong energy type");
   GetAllocated(ref c.DarkEnergy,out actual,out q);
   if(actual.klass!=expected.klass || q==IntPtr.Zero) throw new ArgumentException("wrong instance");
   var e=Marshal.PtrToStructure<Early>(q);
   if(defaults && (e.n!=3 || e.m!=5e-54 || e.theta!=3.1 || e.npoints!=5000 || e.steps!=10 || e.start!=1e-7 || e.tol!=1e-6)) throw new ArgumentException("wrong quintessence data "+e.n+" "+e.m+" "+e.theta+" "+e.npoints+" "+e.start);
   return q;
}
public static Early ReadField(IntPtr ptr) {return Marshal.PtrToStructure<Early>(ptr);}
public static void SetField(IntPtr ptr,Early model) {Marshal.StructureToPtr<Early>(model,ptr,false);}
[DllImport(Lib,EntryPoint="__handles_MOD_get_allocatable_1d_array")]
public static extern int GetArray(ref FArray field,out IntPtr arr);
public static double[] CopyValues(FArray field,int count) {
  IntPtr data;
  int n=GetArray(ref field,out data);
  if(n<=0 || n!=count || n>1000000) throw new ArgumentException("unexpected array length "+n);
  var v=new double[n];
  Marshal.Copy(data,v,0,n);
  return v;
}
}
"@
$module=[Runtime.InteropServices.NativeLibrary]::Load($lib)
$fp=[Runtime.InteropServices.NativeLibrary]::GetExport($module,'__model_MOD_cambparams_selfpointer')
$fd=[Runtime.InteropServices.NativeLibrary]::GetExport($module,'__results_MOD_cambdata_selfpointer')
$Model="q-$Model"
$p=$d=[IntPtr]::Zero
[CambTime]::Allocate([ref]$p,[ref]$fp)
[CambTime]::Allocate([ref]$d,[ref]$fd)
$ini="$Model-ref-control.ini"
(Get-Content "$Model.ini" -Raw) -replace '(?im)^number_of_threads\s*=.*$',"number_of_threads = $env:OMP_THREAD_LIMIT" | Set-Content $ini -Encoding ascii
$len=$ini.Length
if ([CambTime]::Read($p,$ini,[ref]$len,$len) -ne 1) {throw 'params'}
$qfield=[CambTime]::CheckModel($p,$true)
$profile=[CambTime]::ReadField($qfield)
$profile.f=.05
$profile.use_zc=0
$profile.zc=0.
$profile.fde_zc=0.
switch ($Model.Substring(2)) {
 'q3' { }
 'q2' {$profile.n=2.;$profile.theta=2.6;$profile.f=.11;$profile.m=2.5e-54}
 'qfit' { $profile.theta=2.8;$profile.use_zc=1;$profile.zc=3500.;$profile.fde_zc=.08 }
 'q4' { $profile.n=4.;$profile.theta=2.8;$profile.f=.08;$profile.m=1.5e-54 }
 'qfit2' { $profile.theta=3.1;$profile.use_zc=1;$profile.zc=3000.;$profile.fde_zc=.05 }
 'qhalf' { $profile.n=2.5;$profile.theta=2.8;$profile.f=.08;$profile.m=2.5e-54 }
 default { throw "bad $Model" }
}
[CambTime]::SetField($qfield,$profile)
$transferOnly=0
$timeOnly=0
$mode=0
if($Model -like '*tensor*'){$mode=2}
if($Model -like '*vector*'){$mode=1}
Write-Output "Parameters verified, calculating $Model"
$rc=[CambTime]::Get($d,$p,[ref]$transferOnly,[ref]$timeOnly)
if($rc) {
 $ptr=[Runtime.InteropServices.NativeLibrary]::GetExport($module,'__config_MOD_global_error_message')
 $message=[Runtime.InteropServices.Marshal]::PtrToStringAnsi($ptr,1024).Trim()
 Write-Output "CAMB stopped with code $rc $message"
 if ($rc -ne -1 -or $message -notlike '*normalize realistically*'){throw 'unexpected reference failure'}
}
$resolved=[CambTime]::ReadField([CambTime]::CheckModel($d,$false))
$resolved|Select-Object n,f,m,theta,zc,fde_zc,log,linear|ConvertTo-Json|Set-Content "$Model-raw-components.json" -Encoding ascii
$last=2508
$cl=[double[]]::new(4*($last+1))
$ph=[double[]]::new(3*($last+1))
[CambTime]::Cl0($d,[ref]$last,$cl)
[CambTime]::Cl2($d,[ref]$last,$ph)
$T=2.7255e6
$rows=foreach($l in 2..$last){
 $v=@()
 foreach($j in 0..3){$v+=($T*$T*$cl[4*$l+$j]).ToString('R',[Globalization.CultureInfo]::InvariantCulture)}
 $v+=($ph[3*$l]).ToString('R',[Globalization.CultureInfo]::InvariantCulture)
 foreach($j in 1,2){$v+=($T*$ph[3*$l+$j]).ToString('R',[Globalization.CultureInfo]::InvariantCulture)}
 "$l $($v -join ' ')"
}
$rows|Set-Content "$Model-raw-components.dat" -Encoding ascii
Write-Output "$Model $($rows[0])"
[CambTime]::Free([ref]$d,[ref]$fd)
[CambTime]::Free([ref]$p,[ref]$fp)
