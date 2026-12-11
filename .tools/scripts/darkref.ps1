param([string]$Model='cold')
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
$base=Get-Content 'linear.ini' -Raw
$de = switch ($Model) {
 'cold' { "dark_energy_model = fluid`nw = -0.8`nwa = 0.15`ncs2_lam = 0" }
 'sound' { "dark_energy_model = fluid`nw = -0.8`nwa = 0.15`ncs2_lam = 0.08" }
 'ppf' { "dark_energy_model = ppf`nw = -0.8`nwa = 0.15`ncs2_lam = 1" }
 'table' { "dark_energy_model = fluid`nuse_tabulated_w = T`nwafile = fluid-w.dat`ncs2_lam = 0.08" }
 'cross' { "dark_energy_model = ppf`nuse_tabulated_w = T`nwafile = crossing-w.dat`ncs2_lam = 1" }
 'axion' { "dark_energy_model = AxionEffectiveFluid`nAxionEffectiveFluid_w_n = 0.5`nAxionEffectiveFluid_zc = 3000`nAxionEffectiveFluid_fde_zc = 0.05`nAxionEffectiveFluid_theta_i = 2.5" }
 default {throw "Unknown model $Model"}
}
$base=($base -replace '(?m)^(w|cs2_lam)\s+=.*$','') -replace '(?m)^dark_energy_model\s*=.*$',$de
$Model="de-$Model"
$base|Set-Content "$Model.ini" -Encoding ascii
$p=$d=[IntPtr]::Zero
[CambTime]::Allocate([ref]$p,[ref]$fp)
[CambTime]::Allocate([ref]$d,[ref]$fd)
$ini="$Model.ini"
$len=$ini.Length
if ([CambTime]::Read($p,$ini,[ref]$len,$len) -ne 1) {throw 'params'}
if ([CambTime]::Calc($d,$p)) {throw 'background'}
$times=[double[]]@(300,3000,9000,11750,12800)
$q=[double[]]@(.0003,.002,.025)
$n=$times.Length
$nq=$q.Length
$nv=24
$extra=0
$ptr=[IntPtr]::Zero
$values=[double[]]::new($nv*$n*$nq)
$status = [CambTime]::Evolve($d,[ref]$nq,$q,[ref]$n,$times,[ref]$nv,$values,[ref]$extra,[ref]$ptr)
if ($status) {throw "Evolution $status"}
$rows = [Collections.Generic.List[string]]::new()
$rows.Add('k eta a hubble cdm baryon total total_de k2_weyl growth T E phi')
for ($i=0;$i -lt $nq;++$i) {
 for ($j=0;$j -lt $n;++$j) {
  $fields = @(13,15,1,2,6,8,9,16,21,22,23) | ForEach-Object {$values[($i*$n+$j)*$nv+$_].ToString('R',[Globalization.CultureInfo]::InvariantCulture)}
  $rows.Add("$($q[$i]) $($times[$j]) "+($fields -join ' '))
 }
}
$rows | Set-Content "$Model-ref.dat" -Encoding ascii
Write-Output "$Model $($rows[10])"
[CambTime]::Free([ref]$d,[ref]$fd)
[CambTime]::Free([ref]$p,[ref]$fp)
