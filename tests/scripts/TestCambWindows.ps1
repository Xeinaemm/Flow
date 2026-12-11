#Requires -Version 7.0
# Compare every independent entry of the unlensed D_ell matrix (21 cm in mK or fractional brightness).
param(
    [ValidateSet('direct','limber','tabulated','line','fractional','reionization','nonlinear','all')][string]$Profile = 'all',
    [string]$Flow = (Join-Path $PSScriptRoot $(if ($IsWindows) { '../../bin/flow.exe' } else { '../../bin/flow' })),
    [ValidateRange(1,256)][int]$Workers = 1,
    [switch]$Explicit,
    [string]$Output
)
Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$Flow = (Resolve-Path -LiteralPath $Flow).Path
if (!$Output) {
    $workspace = & (Join-Path $PSScriptRoot 'CambWorkspace.ps1')
    $Output = Join-Path $workspace 'results/windows'
}
$null = [IO.Directory]::CreateDirectory($ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($Output))
$reference = Join-Path $PSScriptRoot '../reference'
$cases = @(
    @{ Name='direct'; Model='camb_windows'; Last=20; Limber=0; Switch=401 }
    @{ Name='tabulated'; Model='camb_windows_tabulated'; Last=20; Limber=0; Switch=401 }
    @{ Name='line'; Model='camb_windows_21cm'; Last=20; Limber=0; Switch=401 }
    @{ Name='fractional'; Model='camb_windows_21cm_fractional'; Last=20; Limber=0; Switch=401 }
    @{ Name='reionization'; Model='camb_windows_21cm_reionization'; Last=20; Limber=0; Switch=401 }
    @{ Name='nonlinear'; Model='camb_windows_21cm_nonlinear'; Last=20; Limber=0; Switch=401 }
    @{ Name='limber'; Model='camb_windows_limber'; Last=120; Limber=1; Switch=10 }
)
# A signed cross-spectrum can pass through zero. Normalize its absolute error
# by the geometric mean of the corresponding reference auto-spectra.
$limit = 2.e-5
# E is the rescattered line in the reionization case. Keep the primary and
# brightness checks at their original precision.
$lineElectricLimit = 2.5e-4
$lineElectricCrossLimit = 6.e-5
$sampling = Import-Csv -LiteralPath (Join-Path $reference 'camb_sampling_windows.dat') -Delimiter ' '
foreach ($case in $cases) {
    if ($Profile -ne 'all' -and $case.Name -ne $Profile) { continue }
    $name = $case.Model
    $grid = @($sampling | Where-Object model -eq $name)
    if ($grid.Count -ne 1 -or $grid[0].last -ne $case.Last) { throw "Missing or unexpected grid for $name" }
    $grid = $grid[0]
    $polarized = $case.Name -eq 'reionization'
    $nonlinear = $case.Name -eq 'nonlinear'
    $lineBand = $polarized -or $nonlinear -or $case.Name -in 'line','fractional'
    $fields = 'T','E','P','W1'
    if (!$polarized -and !$nonlinear) { $fields += 'W2' }
    $pairs = for ($i = 0; $i -lt $fields.Count; ++$i) {
        for ($j = $i; $j -lt $fields.Count; ++$j) { "$($fields[$i])x$($fields[$j])" }
    }
    $expected = @(Import-Csv -LiteralPath (Join-Path $reference "$name.dat") -Delimiter ' ')
    if ($expected.Count -ne $case.Last - 1 -or
        ($expected[0].PSObject.Properties.Name -join ' ') -cne "ell $($pairs -join ' ')") {
        throw "Unexpected reference matrix for $name"
    }
    $tabulated = $case.Name -eq 'tabulated'
    if ($Explicit -or $tabulated) {
        if ($Explicit) { $name += '_explicit' }
        $boost = if ($case.Limber) { 1 } else { 50 }
        $arguments = @('--ini', (Join-Path $reference 'camb.ini'), '--camb-grid',
            '--accuracy', '1', '--l-accuracy-boost', '1', '--l-sample-boost', $boost, '--no-lensing',
            '--lmax', $case.Last, '--lens-lmax', $case.Last, '--max-k-eta', '1200', '--limber-windows', $case.Limber)
        if ($nonlinear) {
            $arguments += @('--halofit-model', 'takahashi')
        } else {
            $arguments += '--linear'
        }
        if ($lineBand) {
            $arguments += @('--21cm', '--line-z', '39', '--line-sigma-mhz', '1.42040575', '--line-distortions')
            if ($polarized) {
                $arguments += @('--line-reionization', '--no-late-rad-truncation')
            } elseif (!$nonlinear) {
                $arguments += @('--line-cross-z', '50', '--line-cross-sigma-mhz', '1.4')
            }
            if ($case.Name -eq 'fractional') {
                $arguments += @('--line-ionization', '--line-fractional', '--line-extra',
                    '--line-photon-dipole', '--line-photon-quadrupole')
            }
        } else {
            $arguments += @('--source-windows', '--count-slope', '0.18', '--count-magnification', '--count-rsd',
                '--count-isw', '--count-potential', '--count-doppler', '--count-time-delay')
            if ($tabulated) {
                $arguments += @('--counts-bias-grid', (Join-Path $reference 'camb_windows_bias.dat'),
                    '--lensing-table', (Join-Path $reference 'camb_windows_convergence.dat'))
            } else {
                $arguments += @('--counts-z', '0.8', '--counts-sigma', '0.08', '--counts-bias', '1.2',
                    '--lensing-z', '2', '--lensing-sigma', '0.2')
            }
        }
        if ($case.Limber) { $arguments += @('--limber-phi-lmin', $case.Switch) }
    } else {
        $arguments = @('--ini', (Join-Path $reference "$name.ini"))
    }
    $path = Join-Path $Output "$name.jsonl"
    & $Flow cmb @arguments --workers $Workers --points > $path
    if ($LASTEXITCODE) { throw "Flow failed for $name with exit code $LASTEXITCODE" }
    $seen = @{}
    $primary = @{}
    $summary = $null
    $worst = @{}
    foreach ($line in Get-Content -LiteralPath $path) {
        $row = $line | ConvertFrom-Json
        if ($row.event -eq 'cmb_c_scalar') {
            if ($summary) { throw "Duplicate scalar summary in $path" }
            $summary = $row
            continue
        }
        if ($row.event -eq 'cmb_point') {
            $key = "$($row.solution)/$($row.ell)"
            if ($primary[$key] -or $row.bb -ne 0 -or $row.phi_phi -ne 0) { throw "Unexpected primary row $key" }
            $primary[$key] = $row
            continue
        }
        if ($row.event -ne 'cmb_window_covariance') { continue }
        $ell = [int]$row.ell
        $pair = "$($row.first)x$($row.second)"
        $key = "$pair/$ell"
        if ($ell -lt 2 -or $ell -gt $case.Last -or $row.ell -ne $ell -or $pair -cnotin $pairs -or $seen.ContainsKey($key)) {
            throw "Unexpected or duplicate entry $key in $path"
        }
        # The input power law is identical in both branches. Compare raw
        # decimal tokens before conversion to double for reference statistics.
        if ($line -cnotmatch '"lqc":(?<lqc>[-+.0-9eE]+),"gr":(?<gr>[-+.0-9eE]+)' -or
            $Matches.lqc -cne $Matches.gr -or ![double]::IsFinite($row.gr)) {
            throw "Nonfinite or unequal solution pair $key in $path"
        }
        $seen[$key] = [double]$row.gr
        $target = $expected[$ell - 2]
        $a = "$($row.first)x$($row.first)"
        $b = "$($row.second)x$($row.second)"
        if ([int]$target.ell -ne $ell -or [double]$target.$a -le 0 -or [double]$target.$b -le 0) {
            throw "Invalid reference autos at $key"
        }
        $scale = [Math]::Sqrt([double]$target.$a * [double]$target.$b)
        $fraction = [Math]::Abs($seen[$key] - [double]$target.$pair) / $scale
        if (![double]::IsFinite($fraction)) { throw "Nonfinite residual at $key" }
        if (!$worst[$pair] -or $fraction -gt $worst[$pair].Fraction) {
            $worst[$pair] = [pscustomobject]@{ Pair=$pair; Ell=$ell; Fraction=$fraction; Percent=100*$fraction }
        }
    }
    if (!$summary -or $summary.window_count -ne ($fields.Count - 3) -or $summary.window_lmax -ne $case.Last -or
        $summary.k_nodes -ne $grid.modes -or $summary.ell_nodes -ne $grid.orders -or
        $summary.source_time_nodes -ne $grid.time -or $summary.source_k_nodes -ne $grid.source -or
        $summary.limber_windows -ne $case.Limber -or $summary.limber_phi_lmin -ne $case.Switch -or
        $summary.primary_only -or $summary.alens -ne 0 -or $summary.window_alens -ne 1 -or
        $seen.Count -ne $pairs.Count * ($case.Last - 1) -or $primary.Count -ne 2 * ($case.Last - 1)) {
        throw ("Wrong band, sample grid, remapping or row count in $path. " +
            "Observed modes/orders/time/source $($summary.k_nodes)/$($summary.ell_nodes)/$($summary.source_time_nodes)/$($summary.source_k_nodes), " +
            "expected $($grid.modes)/$($grid.orders)/$($grid.time)/$($grid.source)")
    }
    if ($lineBand) {
        $unit = if ($case.Name -eq 'fractional') { 'fractional' } else { 'mK' }
        $electric = if ($polarized) { '21cm' } else { 'cmb' }
        if ($summary.line_units -cne $unit -or $summary.window_e_field -cne $electric -or
            ($polarized -and !$summary.full_radiation)) { throw "Incorrect line metadata in $path" }
    }
    # CAMB applies its standard temperature normalization to the primary
    # C_ell columns even when the E source is the line polarization.
    $temperature = 2.7255e6
    $conversionTolerance = 2.e-14
    foreach ($ell in 2..$case.Last) {
        $factor = $ell * ($ell + 1.) / (2 * [Math]::PI * $temperature * $temperature)
        foreach ($branch in 'gr','lqc') {
            $row = $primary["$branch/$ell"]
            foreach ($pair in 'TxT','ExE','TxE') {
                $channel = $pair.Replace('x','').ToLowerInvariant()
                $value = $row.$channel * $factor
                if (![double]::IsFinite($value) -or
                    [Math]::Abs($value - $seen["$pair/$ell"]) -gt $conversionTolerance * [Math]::Abs($value)) {
                    throw "Inconsistent units in $branch $pair at ell $ell"
                }
            }
        }
    }
    $report = @($worst.Values | Sort-Object -Property Fraction -Descending)
    $report | Export-Csv -NoTypeInformation -LiteralPath (Join-Path $Output "$name.csv")
    $peak = $report[0]
    Write-Output "$name checked $($seen.Count) entries. Largest scaled error $($peak.Percent)% in $($peak.Pair) at ell $($peak.Ell)."
    foreach ($entry in $report) {
        $bound = $limit
        if ($polarized -and $entry.Pair.Contains('E')) {
            $bound = if ($entry.Pair -eq 'ExE') { $lineElectricLimit } else { $lineElectricCrossLimit }
        }
        if ($entry.Fraction -gt $bound) {
            throw "$($entry.Pair) at ell $($entry.Ell) exceeds the fractional tolerance of $bound"
        }
    }
}
