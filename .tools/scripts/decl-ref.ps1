param([string]$Model='linear',[string]$Flow='multinu',[switch]$Evolution)
$ErrorActionPreference='Stop'
$exports=(Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../obj/exports')).Path
Set-Location -LiteralPath $exports
[Environment]::CurrentDirectory=$exports
$env:OMP_NUM_THREADS='3'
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
[DllImport(Lib,EntryPoint="__handles_MOD_cambdata_cltransferdata")]
public static extern void Transfer(IntPtr data, ref Cl values, ref int mode);
[DllImport(Lib,EntryPoint="__handles_MOD_cambdata_calcbackgroundtheory")]
public static extern int Calc(IntPtr data,IntPtr cp);
[DllImport(Lib,EntryPoint="__handles_MOD_getbackgroundthermalevolution")]
public static extern void Thermal(IntPtr data,ref int nt, [In] double[] times,[Out] double[] outputs);
[DllImport(Lib,EntryPoint="__handles_MOD_camb_timeevolution")]
public static extern int Evolve(IntPtr data,ref int nq,[In] double[] q,ref int nt,[In] double[] times,ref int nv,[Out] double[] values,ref int extra,ref IntPtr ptr);
}
"@
$module=[Runtime.InteropServices.NativeLibrary]::Load($lib)
$fp=[Runtime.InteropServices.NativeLibrary]::GetExport($module,'__model_MOD_cambparams_selfpointer')
$fd=[Runtime.InteropServices.NativeLibrary]::GetExport($module,'__results_MOD_cambdata_selfpointer')
$p=$d=[IntPtr]::Zero
[CambTime]::Allocate([ref]$p,[ref]$fp)
[CambTime]::Allocate([ref]$d,[ref]$fd)
$ini="$Model.ini"
$len=$ini.Length
if ([CambTime]::Read($p,$ini,[ref]$len,$len) -ne 1) {throw 'params'}

$transferOnly=0
$timeOnly=0
$mode=0
if($Model -like '*tensor*'){$mode=2}
if($Model -like '*vector*'){$mode=1}
$rc=[CambTime]::Get($d,$p,[ref]$transferOnly,[ref]$timeOnly)
if($rc){throw "calc $rc"}
$last=2508
$cl=[double[]]::new(4*($last+1))
$ph=[double[]]::new(3*($last+1))
[CambTime]::Cl1($d,[ref]$last,$cl)
[CambTime]::Cl2($d,[ref]$last,$ph)
$T=2.7255e6
$rows=foreach($l in 2..$last){
 $v=@()
 foreach($j in 0..3){$v+=($T*$T*$cl[4*$l+$j]).ToString('R',[Globalization.CultureInfo]::InvariantCulture)}
 $v+=($ph[3*$l]).ToString('R',[Globalization.CultureInfo]::InvariantCulture)
 foreach($j in 1,2){$v+=($T*$ph[3*$l+$j]).ToString('R',[Globalization.CultureInfo]::InvariantCulture)}
 "$l $($v -join ' ')"
}
$rows|Set-Content "$Model-target.dat" -Encoding ascii
Write-Output "$Model $($rows[0])"
[CambTime]::Free([ref]$d,[ref]$fd)
[CambTime]::Free([ref]$p,[ref]$fp)
