param([string]$Model,[int]$Last=600,[switch]$SkipTransfer)
$ErrorActionPreference='Stop'
$exports=(Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../obj/exports')).Path
Set-Location -LiteralPath $exports
[Environment]::CurrentDirectory=$exports
$env:OMP_NUM_THREADS='1'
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
[DllImport(Lib,EntryPoint="__handles_MOD_camb_settensorcls")]
public static extern void Tensor(IntPtr data,ref int lmax,[Out] double[] cls);
[DllImport(Lib,EntryPoint="__camb_MOD_camb_runinifile")]
public static extern int RunIni(string path,ref int length,long actual);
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
[StructLayout(LayoutKind.Sequential)] public struct Matter { public int N; public IntPtr Q,Sigma,V,T; public int Ns,Nv,Nf,Nk,Nz; }
[DllImport(Lib,EntryPoint="__handles_MOD_cambdata_mattertransferdata")]
public static extern void MatterData(IntPtr data,ref Matter values);
[DllImport(Lib,EntryPoint="__handles_MOD_cambdata_getlinearmatterpower")]
public static extern void Pk(IntPtr data, [Out] double[] pk,ref int a,ref int b,ref int hubbleUnits);
[DllImport(Lib,EntryPoint="__handles_MOD_cambdata_getmatterpower")]
public static extern void Regular(IntPtr data, [Out] double[] pk,ref double min,ref double dln,ref int n,ref int a,ref int b);
[DllImport(Lib,EntryPoint="__handles_MOD_cambdata_getnonlinearmatterpower")]
public static extern void NPk(IntPtr data, [Out] double[] pk,ref int a,ref int b,ref int hubbleUnits);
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
$r=[CambTime+Matter]::new()
[CambTime]::MatterData($d,[ref]$r)
$r|Select-Object N,Ns,Nv,Nf,Nk,Nz
if($r.Nf -ne 13 -or $r.N -ne $r.Nk -or $r.Nz -lt $r.Ns -or $r.Ns -lt 1 -or $r.Ns -ne $r.Nv -or $r.Nk -gt 20000){throw "bad matter dimensions"}
function Get-Buffer([IntPtr]$ptr,[int]$count) {
 $values=[double[]]::new($count)
 [Runtime.InteropServices.Marshal]::Copy($ptr,$values,0,$count)
 ,$values
}
$q=Get-Buffer $r.Q $r.N
$sigma=Get-Buffer $r.Sigma $r.Ns
$vd=Get-Buffer $r.V $r.Nv
$tf=[float[]]::new($r.N*$r.Nf*$r.Nz)
[Runtime.InteropServices.Marshal]::Copy($r.T,$tf,0,$tf.Length)
$tt=[double[]]::new($r.N*$r.Ns)
$cb=[double[]]::new($tt.Length)
$tv=[double[]]::new($tt.Length)
$nl=[double[]]::new($tt.Length)
$total=7;$noNu=8;$velocity=11;$unit=0
[CambTime]::Pk($d,$tt,[ref]$total,[ref]$total,[ref]$unit)
[CambTime]::Pk($d,$cb,[ref]$noNu,[ref]$noNu,[ref]$unit)
[CambTime]::Pk($d,$tv,[ref]$total,[ref]$velocity,[ref]$unit)
if(Get-Content $ini | Where-Object {$_ -match '^do_nonlinear\s*=\s*[13]'}) {
 [CambTime]::NPk($d,$nl,[ref]$total,[ref]$total,[ref]$unit)
}
$mink=[double][single]0.0001; $dl=[double][single]0.02
$n=1+[int][Math]::Floor([Math]::Log($q[-1]/.674/$mink)/$dl)
$reg=[double[]]::new($r.Ns*$n)
foreach($column in @(7,8,10)){
 [CambTime]::Regular($d,$reg,[ref]$mink,[ref]$dl,[ref]$n,[ref]$column,[ref]$column)
 $regRows = foreach($j in 0..($r.Ns-1)){
  foreach($i in 0..($n-1)){
    $k=($r.Ns-$j-1)*$n+$i
    "$j "+(($mink*[Math]::Exp($dl*$i)).ToString('R',[Globalization.CultureInfo]::InvariantCulture))+" "+$reg[$k].ToString('R',[Globalization.CultureInfo]::InvariantCulture)
  }
 }
 $regRows | Set-Content "$Model-reg$column.dat" -Encoding ASCII
}
$rows = foreach($j in 0..($r.Ns-1)){
  foreach($i in 0..($r.N-1)){
    $k=($r.Ns-$j-1)*$r.N+$i
    $start=($j*$r.N+$i)*$r.Nf
    $raw=@($q[$i],$tt[$k],$cb[$k],$tv[$k],$nl[$k],$sigma[$j],($vd[$j]/$sigma[$j]))+$tf[$start..($start+$r.Nf-1)]
    "$j "+(($raw|ForEach-Object {([double]$_).ToString('R',[Globalization.CultureInfo]::InvariantCulture)}) -join ' ')
  }
}
$rows|Set-Content "$Model-matter.dat" -Encoding ASCII
Write-Output "$Model k=$($q[0])..$($q[-1]) sig=$sigma"
[CambTime]::Free([ref]$d,[ref]$fd)
[CambTime]::Free([ref]$p,[ref]$fp)
