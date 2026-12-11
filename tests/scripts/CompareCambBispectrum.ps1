#Requires -Version 7.0
# Compare every sorted triangle in a pinned CAMB slice. The two analytic
# inputs are identical, so their serialized rows must also match exactly.
param(
    [Parameter(Mandatory)][string]$Path,
    [ValidateSet('bispectrum','local')][string]$Reference = 'bispectrum'
)
Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$even = 'ttt','tte','tet','tee','ett','ete','eet','eee'
$odd = 'ttb','teb','tbt','tbe','etb','eeb','ebt','ebe','btt','bte','bet','bee'
$triangles = @{}
$localShape = $Reference -eq 'local'
$kind = if ($localShape) { 'local' } else { 'lensing' }
$table = Join-Path $PSScriptRoot "../reference/camb_$Reference.dat"
foreach ($line in [IO.File]::ReadLines($table)) {
    if ($line.StartsWith('#') -or (!$localShape -and !$line.StartsWith('2 '))) { continue }
    $values = $line.Split(' ')
    $key = $values[0..2] -join ','
    if ($triangles.ContainsKey($key)) { throw "Repeated reference triangle $key" }
    $triangles[$key] = $values
}
$solutions = @{ gr=@{}; lqc=@{} }
foreach ($line in [IO.File]::ReadLines((Resolve-Path -LiteralPath $Path).Path)) {
    if (!$line.StartsWith('{"event":"cmb_bispectrum",')) { continue }
    $row = $line | ConvertFrom-Json
    $key = "$($row.l1),$($row.l2),$($row.l3)"
    if ($row.kind -ne $kind -or !$triangles.ContainsKey($key) -or !$solutions.ContainsKey($row.solution)) {
        throw "Unexpected bispectrum in $Path at $key"
    }
    $byTriangle = $solutions[$row.solution]
    if ($byTriangle.ContainsKey($key)) { throw "Duplicate $($row.solution) bispectrum at $key" }
    $byTriangle[$key] = $line.Replace('"solution":"lqc"','"solution":"gr"')
}
$expectedRows = if ($localShape) { 116 } else { 144 }
if ($triangles.Count -ne $expectedRows -or $solutions.gr.Count -ne $triangles.Count -or
    $solutions.lqc.Count -ne $triangles.Count) { throw "Incomplete bispectrum slices in $Path" }

$columns = @{}
foreach ($key in $triangles.Keys | Sort-Object) {
    if ($solutions.gr[$key] -cne $solutions.lqc[$key]) { throw "Analytic solutions disagree at $key" }
    $row = $solutions.gr[$key] | ConvertFrom-Json
    $parity = if (($row.l1 + $row.l2 + $row.l3) % 2) { 'odd' } else { 'even' }
    $fields = if ($parity -eq 'odd') { $odd } else { $even }
    $values = $triangles[$key]
    if ($row.parity -ne $parity -or $values.Count -ne 3 + $fields.Count) { throw "Wrong parity at $key" }
    for ($i=0; $i -lt $fields.Count; ++$i) {
        $field = $fields[$i]
        $actual = $row.$field
        $expected = [double]$values[$i+3]
        if ($null -eq $actual -or ![double]::IsFinite($actual) -or ![double]::IsFinite($expected)) {
            throw "Invalid $field at $key"
        }
        if (!$columns.ContainsKey($field)) {
            $columns[$field] = [Collections.Generic.List[object]]::new()
        }
        $columns[$field].Add([pscustomobject]@{
            Triangle=$key; Expected=$expected; Residual=([double]$actual-$expected)
        })
    }
}
$channels = if ($localShape) { $even } else { $even + $odd }
foreach ($field in $channels) {
    $observations = $columns[$field]
    $signal = $errorSum = $peak = $maxAbsolute = 0.
    $worst = ''
    # Relative errors exclude symmetry zeros. Absolute and RMS errors
    # include every row, including zeros and near-cancelling triangles.
    $relative = foreach ($obs in $observations) {
        $signal += $obs.Expected * $obs.Expected
        $errorSum += $obs.Residual * $obs.Residual
        $maxAbsolute = [Math]::Max($maxAbsolute, [Math]::Abs($obs.Residual))
        if ($obs.Expected -eq 0.) { continue }
        $fraction = 100. * [Math]::Abs($obs.Residual / $obs.Expected)
        if ($fraction -gt $peak) { $peak=$fraction; $worst=$obs.Triangle }
        $fraction
    }
    if (!($signal -gt 0.)) { throw "Empty signal for $field" }
    [Array]::Sort($relative)
    $middle = $relative.Count -shr 1
    $median = if ($relative.Count % 2) { $relative[$middle] }
              else { ($relative[$middle-1]+$relative[$middle])/2 }
    [pscustomobject]@{
        Channel=$field; Triangles=$observations.Count; MedianPct=$median
        RmsPct=(100.*[Math]::Sqrt($errorSum/$signal)); MaxPct=$peak
        WorstTriangle=$worst; MaxAbsolute=$maxAbsolute
    }
}
