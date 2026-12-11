#Requires -Version 7.0
# The pinned temperature kernels use CAMB's five-digit alpha, beta and
# alpha_beta_r exports. Check the entire radial grid before sampling them.
param([Parameter(Mandatory)][string]$Path)
Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$firstEll, $lastEll, $shellCount, $referenceCount = 2, 12, 1953, 41
$orders = $lastEll - $firstEll + 1
$channels = 'r_mpc','alpha_t','beta_t'
$reference = @{}
$table = Join-Path $PSScriptRoot '../reference/camb_local_radial.dat'
foreach ($line in [IO.File]::ReadLines($table)) {
    if ($line.StartsWith('#')) { continue }
    $values = [double[]]$line.Split(' ')
    $shell = [int]$values[0]
    if ($values.Count -ne 2 + 2*$orders -or $shell -lt 0 -or $shell -ge $shellCount -or
        $reference.ContainsKey($shell)) { throw "Invalid reference shell $shell" }
    $reference[$shell] = $values
}
if ($reference.Count -ne $referenceCount) { throw 'Incomplete radial reference' }

# This profile has identical primordial spectra for both solutions. Compare
# the unrounded JSON strings as well as checking all four finite kernels.
$expectedRows = $orders * $shellCount
$paired = [string[]]::new($expectedRows)
$offset = @{ gr=0; lqc=0 }
$observations = @{}
foreach ($name in $channels) { $observations[$name] = [Collections.Generic.List[object]]::new() }
$radius = $width = 0.
foreach ($line in [IO.File]::ReadLines((Resolve-Path -LiteralPath $Path).Path)) {
    if (!$line.StartsWith('{"event":"cmb_bispectrum_radial",')) { continue }
    $gr = $line.Contains('"solution":"gr"')
    $solution = if ($gr) { 'gr' } else { 'lqc' }
    $index = $offset[$solution]++
    if ($index -ge $expectedRows) { throw "Unexpected extra $solution radial row" }
    if ($gr) {
        if ($paired[$index] -cne $line) { throw "Analytic radial solutions disagree at row $index" }
        continue
    }
    $paired[$index] = $line.Replace('"solution":"lqc"','"solution":"gr"')
    $row = $line | ConvertFrom-Json
    $order = $index % $orders
    $ell = $firstEll + $order
    $shell = [int](($index - $order) / $orders)
    if ($row.solution -ne $solution -or $row.ell -ne $ell) { throw "Wrong radial order at row $index" }
    foreach ($field in 'r_mpc','dr_mpc','alpha_t','beta_t','alpha_e','beta_e') {
        if ($null -eq $row.$field -or ![double]::IsFinite($row.$field)) { throw "Invalid $field at row $index" }
    }
    if ($order -eq 0) {
        if ($row.r_mpc -le $radius -or $row.dr_mpc -le 0.) { throw "Invalid shell $shell" }
        $radius, $width = $row.r_mpc, $row.dr_mpc
    } elseif ($radius -ne $row.r_mpc -or $width -ne $row.dr_mpc) {
        throw "Inconsistent radius or width at shell $shell"
    }
    if (!$reference.ContainsKey($shell)) { continue }
    $values = $reference[$shell]
    foreach ($field in $channels) {
        if ($field -eq 'r_mpc' -and $order) { continue }
        $column = switch ($field) {
            'r_mpc' { 1 }
            'alpha_t' { 2 + $order }
            'beta_t' { 2 + $orders + $order }
        }
        $expected = $values[$column]
        if (![double]::IsFinite($expected)) { throw "Nonfinite reference $field at shell $shell" }
        $observations[$field].Add([pscustomobject]@{
            Shell=$shell; Ell=$ell; Expected=$expected; Residual=([double]$row.$field - $expected)
        })
    }
}
if ($offset.gr -ne $expectedRows -or $offset.lqc -ne $expectedRows) { throw "Incomplete radial kernels in $Path" }

foreach ($field in $channels) {
    $power = $errorSum = $peak = $maximum = 0.
    $worstShell = $worstEll = $null
    foreach ($obs in $observations[$field]) {
        $power += $obs.Expected * $obs.Expected
        $errorSum += $obs.Residual * $obs.Residual
        if ([Math]::Abs($obs.Residual) -gt $maximum) {
            $maximum = [Math]::Abs($obs.Residual)
            $worstShell, $worstEll = $obs.Shell, $obs.Ell
        }
        if ($obs.Expected) { $peak = [Math]::Max($peak, 100.*[Math]::Abs($obs.Residual / $obs.Expected)) }
    }
    if (!($power -gt 0.)) { throw "Empty radial signal for $field" }
    [pscustomobject]@{
        Channel=$field; Values=$observations[$field].Count; RmsPct=(100.*[Math]::Sqrt($errorSum/$power))
        MaxPct=$peak; MaxAbsolute=$maximum; MaxAbsoluteShell=$worstShell; MaxAbsoluteEll=$worstEll
    }
}
