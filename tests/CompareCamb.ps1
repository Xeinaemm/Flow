# Compare one or more successive Flow JSONL runs with fixed CAMB 1.6.6 data.
param(
    [Parameter(Mandatory)][string[]]$Path,
    [ValidateSet('linear','mead','normal','inverted','sterile','saved','unlensed')][string]$Reference = 'saved',
    [ValidateRange(2,2508)][int]$First = 30,
    [ValidateRange(2,2508)][int]$Last = 2508,
    [ValidateSet('gr','lqc')][string]$Solution = 'gr',
    [switch]$Cross
)
Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
. (Join-Path $PSScriptRoot 'CambReference.ps1')
if ($First -gt $Last) { throw 'Empty multipole range' }
if ($Cross -and $Reference -in 'saved','unlensed') { throw 'This reference lacks lensing cross spectra' }
$size = $Last - $First + 1
$primary = if ($Reference -eq 'unlensed') { 'tt','ee','te' } else { 'tt','ee','bb','te','phi_phi' }
$crossKeys = 'phi_t','phi_e'
$channels = $primary
if ($Cross) { $channels += $crossKeys }
$scaleBy = @{ te=@('tt','ee'); phi_t=@('phi_phi','tt'); phi_e=@('phi_phi','ee') }
$ref = Get-CambReference $Reference $channels $First $Last
$before = $null

function Get-Median([double[]]$Values) {
    [Array]::Sort($Values)
    $mid = $Values.Length -shr 1
    if ($Values.Length % 2) { return $Values[$mid] }
    return ($Values[$mid-1] + $Values[$mid]) / 2
}

$percentile95 = [int][Math]::Ceiling(.95 * $size) - 1
foreach ($item in $Path) {
    $rows = @{}
    foreach ($key in $channels) { $rows[$key] = [double[]]::new($size) }
    $count = 0
    $crossCount = 0
    $meta = $null
    foreach ($line in [IO.File]::ReadLines((Resolve-Path -LiteralPath $item).Path)) {
        $point = ConvertFrom-Json -InputObject $line
        if (!$point.PSObject.Properties['event']) { continue }
        if ($point.event -eq 'cmb_c_scalar') {
            if ($null -ne $meta -or $point.primordial_model -ne 'power-law') { throw "Expected one power-law run in $item" }
            if ($Reference -eq 'unlensed' -and $point.alens -ne 0.) { throw "Expected --alens 0 for $item" }
            $meta = $point
            continue
        }
        if ($point.event -ne 'cmb_point' -and !($Cross -and $point.event -eq 'cmb_lens_cross')) { continue }
        if ($point.ell -lt $First -or $point.ell -gt $Last) { continue }
        if ($point.event -eq 'cmb_lens_cross') {
            $pos = $crossCount++
            $fields = $crossKeys
            $prefix = "${Solution}_"
        } else {
            if ($point.solution -ne $Solution) { continue }
            $pos = $count++
            $fields = $primary
            $prefix = ''
        }
        if ($point.ell -ne ($First + $pos)) { throw "Unexpected multipole in $item" }
        foreach ($key in $fields) {
            $value = $point."$prefix$key"
            if ($null -eq $value -or ![double]::IsFinite($value)) { throw "Invalid $key in $item" }
            $rows[$key][$pos] = $value
        }
    }
    if ($null -eq $meta -or $count -ne $size -or ($Cross -and $crossCount -ne $size)) {
        throw "Incomplete scalar run in $item"
    }
    foreach ($key in $channels) {
        $errors = [double[]]::new($size)
        $changes = [double[]]::new($size)
        for ($i = 0; $i -lt $size; ++$i) {
            # At zero crossings normalize a signed cross spectrum by the
            # geometric mean of the corresponding reference auto spectra.
            $scale = $ref[$key][$i]
            if ($scaleBy.ContainsKey($key)) {
                $x,$y = $scaleBy[$key]
                $scale = [Math]::Sqrt($ref[$x][$i] * $ref[$y][$i])
            }
            if (!($scale -gt 0)) { throw "Invalid $key normalization at ell=$($i + $First)" }
            $errors[$i] = 100 * [Math]::Abs(($rows[$key][$i] - $ref[$key][$i]) / $scale)
            if ($before) {
                $changes[$i] = 100 * [Math]::Abs(($rows[$key][$i] - $before[$key][$i]) / $scale)
            }
        }
        $worst = [Array]::IndexOf($errors, ($errors | Measure-Object -Maximum).Maximum) + $First
        [pscustomobject]@{
            File = $item
            Reference = $Reference
            Solution = $Solution
            Nodes = $meta.k_nodes
            Channel = $key
            MedianPct = Get-Median $errors
            P95Pct = $errors[$percentile95]
            MaxPct = $errors[-1]
            WorstEll = $worst
            MedianStepPct = if ($before) { Get-Median $changes }
            P95StepPct = if ($before) { $changes[$percentile95] }
            MaxStepPct = if ($before) { $changes[-1] }
        }
    }
    $before = $rows
}
