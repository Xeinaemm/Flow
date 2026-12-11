# Compare one or more successive Flow JSONL runs with fixed CAMB 1.6.6 data.
param(
    [Parameter(Mandatory)][string[]]$Path,
    [ValidateSet('linear','mead','saved')][string]$Reference = 'saved',
    [ValidateRange(2,2508)][int]$First = 30,
    [ValidateRange(2,2508)][int]$Last = 2508
)
Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
if ($First -gt $Last) { throw 'Empty multipole range' }
$size = $Last - $First + 1
$channels = 'tt','ee','bb','te','phi_phi'
$ref = @{}
$before = $null
foreach ($key in $channels) { $ref[$key] = [double[]]::new($size) }
$offset = @{ linear = 1; mead = 8; saved = 15 }[$Reference]
$data = Get-Content (Join-Path $PSScriptRoot 'reference/camb166.dat')
for ($i = 0; $i -lt $size; ++$i) {
    $ell = $i + $First
    $fields = $data[$ell-1].Split(' ')
    if ([int]$fields[0] -ne $ell -or $fields.Count -ne 20) { throw "Invalid reference at ell=$ell" }
    $ll = $ell * ($ell + 1.)
    for ($j = 0; $j -lt $channels.Count; ++$j) {
        $value = [double]$fields[$offset+$j]
        if ($Reference -ne 'saved') {
            $value *= 2 * [Math]::PI / $ll
            if ($j -eq 4) { $value /= $ll }
        }
        $ref[$channels[$j]][$i] = $value
    }
}

function Get-Median([double[]]$Values) {
    [Array]::Sort($Values)
    $mid = $Values.Length -shr 1
    if ($Values.Length % 2) { return $Values[$mid] }
    return ($Values[$mid-1] + $Values[$mid]) / 2
}

foreach ($item in $Path) {
    $rows = @{}
    foreach ($key in $channels) { $rows[$key] = [double[]]::new($size) }
    $count = 0
    $meta = $null
    foreach ($line in [IO.File]::ReadLines((Resolve-Path -LiteralPath $item).Path)) {
        $point = ConvertFrom-Json -InputObject $line
        if (!$point.PSObject.Properties['event']) { continue }
        if ($point.event -eq 'cmb_c_scalar') {
            if ($null -ne $meta -or $point.primordial_model -ne 'power-law') { throw "Expected one power-law run in $item" }
            $meta = $point
            continue
        }
        if ($point.event -ne 'cmb_point' -or $point.solution -ne 'gr' -or
            $point.ell -lt $First -or $point.ell -gt $Last) { continue }
        if ($point.ell -ne ($First + $count)) { throw "Unexpected multipole in $item" }
        foreach ($key in $channels) {
            if ($null -eq $point.$key -or ![double]::IsFinite($point.$key)) { throw "Invalid $key in $item" }
            $rows[$key][$count] = $point.$key
        }
        ++$count
    }
    if ($null -eq $meta -or $count -ne $size) { throw "Incomplete scalar run in $item" }
    foreach ($key in $channels) {
        $errors = [double[]]::new($size)
        $changes = [double[]]::new($size)
        for ($i = 0; $i -lt $size; ++$i) {
            # Use the covariance scale for signed TE near its zero crossings.
            $scale = $ref[$key][$i]
            if ($key -eq 'te') { $scale = [Math]::Sqrt($ref.tt[$i] * $ref.ee[$i]) }
            $errors[$i] = 100 * [Math]::Abs(($rows[$key][$i] - $ref[$key][$i]) / $scale)
            if ($before) {
                $changes[$i] = 100 * [Math]::Abs(($rows[$key][$i] - $before[$key][$i]) / $scale)
            }
        }
        [pscustomobject]@{
            File = $item
            Nodes = $meta.k_nodes
            Channel = $key
            MedianPct = Get-Median $errors
            P95Pct = $errors[[int][Math]::Ceiling(.95 * $size) - 1]
            MaxPct = $errors[-1]
            MedianStepPct = if ($before) { Get-Median $changes }
            MaxStepPct = if ($before) { $changes[-1] }
        }
    }
    $before = $rows
}
