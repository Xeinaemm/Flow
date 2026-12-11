#Requires -Version 7.0
# Compare every 21 cm transfer, selected-field power, sigma and sharp-band D_ell.
param(
    [ValidateSet('brightness','fractional','all')][string]$Profile = 'all',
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
    $Output = Join-Path $workspace 'results/line'
}
$null = [IO.Directory]::CreateDirectory($ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($Output))
$reference = Join-Path $PSScriptRoot '../reference'
$profiles = @(
    @{ Name='brightness'; Model='camb_21cm_transfer'; Units='mK'; Field=4; Full=1 }
    @{ Name='fractional'; Model='camb_21cm_transfer_fractional'; Units='fractional'; Field=5; Full=0 }
)
$redshifts = 99,50,39
$lastEpoch = $redshifts.Count - 1
$epochCount = if ($Explicit) { 1 } else { $redshifts.Count }
$coordinateLimit = 5.e-10
$transferLimit = 1.e-5
$powerLimit = 2.e-5
$sigmaLimit = 1.5e-6
$angularLimit = 2.e-6

function Test-LineValue($Actual, [double]$Expected, [string]$Field, [double]$Limit, [double]$Rounding = 0.) {
    if ($null -eq $Actual -or ![double]::IsFinite($Actual) -or ![double]::IsFinite($Expected)) {
        throw "$location invalid $Field"
    }
    $difference = [Math]::Abs($Actual - $Expected)
    if ($difference -gt ($Limit * [Math]::Abs($Expected) + $Rounding)) {
        throw "$location $Field expected $Expected, received $Actual"
    }
    $relative = if ($Expected) { $difference / [Math]::Abs($Expected) } else { 0. }
    if ($relative -gt $worst[$Field]) { $worst[$Field] = $relative }
}

# The fiducial input uses the same primordial spectrum on both paths.
# Compare the full serialized binary128 values before converting for the
# lower-precision reference check.
function Test-LinePair([string]$Json, [string]$Field) {
    $lqc = [regex]::Match($Json, '"lqc_' + $Field + '":([^,}]+)').Groups[1].Value
    $gr = [regex]::Match($Json, '"gr_' + $Field + '":([^,}]+)').Groups[1].Value
    if (!$gr -or $lqc -cne $gr) { throw "$location unequal primordial solutions for $Field" }
}

foreach ($case in $profiles) {
    if ($Profile -ne 'all' -and $case.Name -ne $Profile) { continue }
    $model = $case.Model
    $controls = @{ T=@(); C=@(); S=@() }
    foreach ($line in Get-Content -LiteralPath (Join-Path $reference "$model.dat")) {
        if ($line.StartsWith('#')) { continue }
        $fields = $line -split '\s+'
        if (!$Explicit -or [int]$fields[1] -eq $lastEpoch) { $controls[$fields[0]] += ,$fields }
    }
    $arguments = @('--ini', (Join-Path $reference "$model.ini"), '--workers', $Workers)
    if ($Explicit) {
        # The reference uses equal log steps in physical k. Reconstruct the
        # same nodes from its endpoints and ask for only the final epoch.
        $arguments += @('--matter-power', $redshifts[$lastEpoch], '--k-min', $controls.T[0][2],
            '--k-max', $controls.T[-1][2], '--k-nodes', $controls.T.Count)
        $model += '_explicit'
    }
    $path = Join-Path $Output "$model.jsonl"
    & $Flow cmb @arguments > $path
    if ($LASTEXITCODE) { throw "Flow failed for $model with exit code $LASTEXITCODE" }
    $seen = @{ T=0; C=0; S=0 }
    $worst = @{}
    $grid = $null
    foreach ($line in Get-Content -LiteralPath $path) {
        $row = $line | ConvertFrom-Json
        if ($row.event -eq 'cmb_transfer_grid') {
            if ($grid -or $row.redshifts -ne $epochCount -or $row.line_units -cne $case.Units -or
                $row.k_nodes * $row.redshifts -ne $controls.T.Count) { throw "Wrong transfer grid for $model" }
            if ($Explicit -and ($row.explicit_grid -ne 1 -or $row.interpolated_nodes -ne 0)) {
                throw "The requested modes were resampled for $model"
            }
            $grid = $row
            continue
        }
        $kind = switch ($row.event) {
            'cmb_matter_power' { 'T' }
            'cmb_matter_sigma' { 'S' }
            'cmb_21cm_cl' { 'C' }
            default { throw "Unexpected output $($row.event) for $model" }
        }
        $index = $seen[$kind]++
        $location = "$model $kind row $index"
        if (!$grid -or $index -ge $controls[$kind].Count) { throw "$location unexpected row" }
        $expected = $controls[$kind][$index]
        if ($row.z -ne $redshifts[[int]$expected[1]]) { throw "$location wrong redshift" }
        if ($kind -ne 'C' -and $row.transfer_power_var -ne $case.Field) { throw "$location wrong transfer field" }
        switch ($kind) {
            'T' {
                if ($row.full_radiation -ne $case.Full) { throw "$location wrong radiation hierarchy" }
                Test-LineValue $row.k_mpc_inv $expected[2] 'k' $coordinateLimit
                Test-LineValue $row.line_transfers.monopole $expected[3] 'monopole' $transferLimit
                Test-LineValue $row.line_transfers.velocity_gradient $expected[4] 'velocity' $transferLimit
                Test-LineValue $row.line_transfers.matter_temperature $expected[5] 'temperature' $transferLimit
                Test-LineValue $row.gr_field_mpc3 $expected[6] 'power' $powerLimit
                Test-LinePair $line 'field_mpc3'
            }
            'S' {
                Test-LineValue $row.gr_sigma $expected[2] 'sigma' $sigmaLimit
                Test-LineValue $row.gr_fsigma $expected[3] 'fsigma' $sigmaLimit
                Test-LinePair $line 'sigma'
                Test-LinePair $line 'fsigma'
            }
            'C' {
                if ($row.ell -ne [int]$expected[2]) { throw "$location wrong multipole" }
                # CAMB writes E15.5 here. Allow half of its last printed decimal
                # in addition to the relative integration tolerance.
                $number = $expected[3] -split 'E'
                $digits = $number[0].Split('.')[1].Length
                $rounding = 0.5 * [Math]::Pow(10., [int]$number[1] - $digits)
                Test-LineValue $row.gr_dl $expected[3] 'dl' $angularLimit $rounding
                Test-LinePair $line 'dl'
            }
        }
    }
    foreach ($kind in $controls.Keys) {
        if (!$seen[$kind] -or $seen[$kind] -ne $controls[$kind].Count) { throw "Incomplete $kind for $model" }
    }
    Write-Output "$model checked $($seen.T) transfers, $($seen.S) sigma rows and $($seen.C) sharp multipoles."
    Write-Output "Peak differences in percent including reference rounding"
    $worst.Keys | Sort-Object | ForEach-Object { Write-Output "$_ $($worst[$_] * 100)" }
}
