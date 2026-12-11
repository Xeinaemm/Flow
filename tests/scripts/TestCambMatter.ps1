#Requires -Version 7.0
# End-to-end scalar transfers against CAMB. The executable is the
# only solver used here. All models and redshifts use the same cuts.
param(
    [string]$Flow = (Join-Path $PSScriptRoot $(if ($IsWindows) { '../../bin/flow.exe' } else { '../../bin/flow' })),
    [ValidateRange(1,256)][int]$Workers = 1,
    [switch]$FromIni,
    [switch]$ShowProgress,
    [ValidateSet('all','degenerate','hierarchy')][string]$Family = 'all',
    [string]$Output
)
Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$Flow = (Resolve-Path -LiteralPath $Flow).Path
if (!$Output) {
    $workspace = & (Join-Path $PSScriptRoot 'CambWorkspace.ps1')
    $Output = Join-Path $workspace 'results/matter'
}
$null = [IO.Directory]::CreateDirectory($ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($Output))
$Output = (Resolve-Path -LiteralPath $Output).Path
$reference = Join-Path $PSScriptRoot '../reference'
$ini = @{}
foreach ($line in Get-Content (Join-Path $reference 'camb_matter.ini')) {
    if ($line -match '^([a-zA-Z0-9_]+)\s*=\s*(\S+)') { $ini[$Matches[1]] = $Matches[2] }
}
$hubbleUnit = 100.0
$h = [double]$ini.hubble / $hubbleUnit
$powerUnit = $h * $h * $h
$logStep = 1.0 / [double]$ini.transfer_k_per_logint
$transferFields = 'k_h_mpc_inv','cdm','baryon','photon','nu','mass_nu','total',
                  'no_nu','total_de','weyl','v_cdm','v_b','v_b_minus_v_c','psi_n','phi_n'
# Run the pinned profile without overriding its density, k range or redshifts.
# The transfer array is stored by CAMB as binary32. The linear spectra,
# growth rates and unrounded evolution wavenumbers are binary64 exports.
function Test-TransferProfile {
    $expected = Import-Csv (Join-Path $reference 'camb_matter_grid.dat') -Delimiter ' '
    $sigmas = Import-Csv (Join-Path $reference 'camb_matter_sigma.dat') -Delimiter ' '
    $profile = Join-Path $reference 'camb_matter.ini'
    $path = Join-Path $Output 'matter-ini.jsonl'
    $params = @('cmb','--ini',$profile,'--workers',$Workers)
    if ($ShowProgress) { $params += '--progress' }
    & $Flow @params > $path
    if ($LASTEXITCODE) { throw 'Solver failed for the pinned matter profile' }
    $actual = Get-Content -LiteralPath $path | ConvertFrom-Json
    $grid = $actual[0]
    $epochs = [int]$ini.transfer_num_redshifts
    $modes = $grid.k_nodes
    if ($grid.event -ne 'cmb_transfer_grid' -or $grid.redshifts -ne $epochs -or
        $sigmas.Count -ne $epochs -or $expected.Count -ne $epochs*$modes -or
        $grid.interpolated_nodes -ne 0 -or $grid.high_precision -ne 1 -or
        $grid.accurate_massive -ne 1 -or $grid.transfer_k_per_logint -ne [int]$ini.transfer_k_per_logint -or
        $actual.Count -ne 1 + $epochs*($modes+1)) {
        throw 'Incorrect transfer grid or output length'
    }

    $powerFields = 'k_mpc_inv','gr_linear_mpc3','gr_cb_mpc3','gr_density_velocity_mpc3'
    $growthFields = 'gr_sigma','gr_fsigma'
    $fields = $powerFields + $transferFields
    $limits = @{ k_mpc_inv=1.e-9; k_h_mpc_inv=1.e-7; gr_sigma=3.e-6; gr_fsigma=3.e-6 }
    $defaultLimit = 2.e-5
    $errors = @{}
    foreach ($field in ($fields + $growthFields)) {
        $size = if ($field -in $growthFields) { $epochs } else { $expected.Count }
        $errors[$field] = [double[]]::new($size)
    }
    for ($j = 0; $j -lt $epochs; ++$j) {
        $first = 1 + $j*($modes+1)
        $z = [double]$sigmas[$j].z
        $growth = $actual[$first+$modes]
        if ($growth.event -ne 'cmb_matter_sigma' -or $growth.z -ne $z -or
            $growth.transfer_power_var -ne [int]$ini.transfer_power_var -or
            $growth.gr_sigma -ne $growth.lqc_sigma -or $growth.gr_fsigma -ne $growth.lqc_fsigma) {
            throw "Incorrect growth record at z=$z"
        }
        foreach ($field in $growthFields) {
            $errors[$field][$j] = [Math]::Abs($growth.$field / [double]$sigmas[$j].$field - 1.)
        }
        for ($i = 0; $i -lt $modes; ++$i) {
            $index = $j*$modes + $i
            $row = $actual[$first+$i]
            $ref = $expected[$index]
            if ($row.event -ne 'cmb_matter_power' -or $row.z -ne $z -or [double]$ref.z -ne $z -or
                $row.transfer_power_var -ne [int]$ini.transfer_power_var -or $row.nu_hierarchy -ne 'explicit' -or
                $row.gr_linear_mpc3 -ne $row.lqc_linear_mpc3 -or $row.gr_field_mpc3 -ne $row.gr_linear_mpc3) {
                throw "Incorrect matter record at z=$z, mode $i"
            }
            foreach ($field in $fields) {
                $value = if ($field -in $powerFields) { $row.$field } else { $row.transfers.$field }
                $target = [double]$ref.$field
                if ($null -eq $value -or ![double]::IsFinite($value) -or $target -eq 0.) {
                    throw "Invalid $field at z=$z, mode $i"
                }
                $errors[$field][$index] = [Math]::Abs($value / $target - 1.)
            }
        }
    }

    $failed = [Collections.Generic.List[string]]::new()
    foreach ($field in ($fields + $growthFields)) {
        $v = $errors[$field]
        $worst = [Array]::IndexOf($v, ($v | Measure-Object -Maximum).Maximum)
        $row = if ($field -in $growthFields) { $sigmas[$worst] } else { $expected[$worst] }
        $k = if ($field -in $powerFields -or $field -in $transferFields) { [double]$row.k_mpc_inv }
        [Array]::Sort($v)
        $limit = if ($limits.ContainsKey($field)) { $limits[$field] } else { $defaultLimit }
        if (![double]::IsFinite($v[-1]) -or $v[-1] -gt $limit) { $failed.Add("$field at z=$($row.z) k=$k") }
        [pscustomobject]@{ Case='matter-ini'; Field=$field; MedianPct=100*$v[$v.Count -shr 1]
            MaxPct=100*$v[-1]; WorstZ=$row.z; WorstK=$k; LimitPct=100*$limit }
    }
    if ($failed.Count) { throw ("CAMB profile mismatch in " + ($failed -join ', ')) }
}

if ($FromIni) {
    if ($PSBoundParameters.ContainsKey('Family')) { throw 'Use -FromIni separately from -Family.' }
    Test-TransferProfile
    return
}

$groups = @()
if ($Family -ne 'hierarchy') {
    $groups += Import-Csv (Join-Path $reference 'camb_matter.dat') -Delimiter ' ' |
        Group-Object species,sum_mnu_ev,z
}
if ($Family -ne 'degenerate') {
    $groups += Import-Csv (Join-Path $reference 'camb_hierarchy.dat') -Delimiter ' ' |
        Group-Object hierarchy,meff_sterile_ev,neff,species,sum_mnu_ev,z
}
$mead = Import-Csv (Join-Path $reference 'camb_matter_mead.dat') -Delimiter ' '
# The reference solver stores transfers as binary32 and powers as binary64.
$transferLimit = 2.e-5
$limits = @{ v_b_minus_v_c=1.e-3; p_h=3.e-5; mead_h=2.e-4 }
$expectedSigma = @{}
foreach ($row in Import-Csv (Join-Path $reference 'camb_matter_growth.dat') -Delimiter ' ') {
    $expectedSigma.Add("$($row.model)-$($row.z)", $row)
}
$sigmaTolerance = 3.e-6
$tested = 0
$failed = [Collections.Generic.List[string]]::new()
foreach ($group in $groups) {
    $table = $group.Group
    $first = $table[0]
    $z = $first.z
    $hierarchy = 'degenerate'
    $sterile = 0.
    if ($first.PSObject.Properties['hierarchy']) {
        $hierarchy = $first.hierarchy
        $sterile = [double]$first.meff_sterile_ev
    }
    $label = if ($sterile -gt 0) { 'sterile' } else { $hierarchy }
    $case = "m$($first.sum_mnu_ev)-n$($first.species)-z$z"
    if ($hierarchy -ne 'degenerate') { $case = "$label-$case" }
    $count = $table.Count
    if ($count -ne $mead.Count) { throw "Invalid reference length for $case" }
    # CAMB prints rounded k/h. Recover the grid origin from all its samples
    # to avoid magnifying a single rounded endpoint through the whole run.
    $origins = [double[]]::new($count)
    for ($i = 0; $i -lt $count; ++$i) {
        $origins[$i] = $h * [double]$table[$i].k_h_mpc_inv * [Math]::Exp(-$i*$logStep)
    }
    [Array]::Sort($origins)
    $kMin = $origins[$count -shr 1]
    $kMax = $kMin * [Math]::Exp(($count-1)*$logStep)
    $params = @('cmb','--matter-power',$z,'--power-law','--transfers','--sigma8',
        '--workers',$Workers,'--sum-mnu',$first.sum_mnu_ev,
        '--accuracy',$ini.accuracy_boost,'--k-min',$kMin,'--k-max',$kMax,'--k-nodes',$count)
    if ($hierarchy -eq 'degenerate') {
        $params += '--massive-neutrinos',$first.species
    } else {
        $params += '--nu-hierarchy',$hierarchy,'--meff-sterile',$sterile,'--neff',$first.neff
    }
    $includeMead = $hierarchy -eq 'degenerate' -and [double]$first.sum_mnu_ev -eq 0.06
    $fields = $transferFields + 'p_h'
    if ($includeMead) {
        # The pinned transfer-only run ends exactly on the last printed mode.
        $params += '--halofit-model','mead2020','--nonlinear-k-max',$kMax
        $fields += 'mead_h'
    }
    if ($ShowProgress) { $params += '--progress' }
    $path = Join-Path $Output "matter-$case.jsonl"
    & $Flow @params > $path
    if ($LASTEXITCODE) { throw "Solver failed for $case" }
    $actual = Get-Content -LiteralPath $path | ConvertFrom-Json
    if ($actual.Count -ne ($count+1) -or $actual[-1].event -ne 'cmb_matter_sigma') {
        throw "Expected $count transfers followed by sigma8 for $case"
    }
    $errors = @{}
    foreach ($field in $fields) { $errors[$field] = [double[]]::new($count) }
    for ($i = 0; $i -lt $count; ++$i) {
        $row = $actual[$i]
        $ref = $table[$i]
        if ($row.event -ne 'cmb_matter_power' -or $row.z -ne [double]$z -or
            $row.nu_hierarchy -ne $hierarchy -or $row.meff_sterile_ev -ne $sterile -or
            $row.sum_mnu_ev -ne [double]$first.sum_mnu_ev -or
            $row.massive_neutrinos -ne [int]$first.species -or $row.gr_linear_mpc3 -ne $row.lqc_linear_mpc3) {
            throw "Incorrect transfer metadata or solution mismatch for $case at $i"
        }
        foreach ($field in $fields) {
            if ($field -eq 'mead_h') {
                if ($mead[$i].k_h_mpc_inv -ne $ref.k_h_mpc_inv) { throw 'Mead grid mismatch' }
                $value = $row.gr_halofit_mpc3 * $powerUnit
                $target = [double]$mead[$i]."p_h_z$z"
            } elseif ($field -eq 'p_h') {
                $value = $row.gr_linear_mpc3 * $powerUnit
                $target = [double]$ref.p_h
            } else {
                $value = $row.transfers.$field
                $target = [double]$ref.$field
            }
            if ($null -eq $value -or ![double]::IsFinite($value) -or $target -eq 0.) {
                throw "Invalid $case $field at $i"
            }
            $errors[$field][$i] = [Math]::Abs($value / $target - 1.)
        }
    }
    $model = if ($hierarchy -ne 'degenerate') { $label }
             elseif ($includeMead) { 'light' }
             elseif ([int]$first.species -eq 3) { 'triple' }
             else { 'heavy' }
    $expected = $expectedSigma["$model-$z"]
    foreach ($field in 'gr_sigma','gr_fsigma') {
        $difference = [Math]::Abs($actual[-1].$field / [double]$expected.$field - 1.)
        if (![double]::IsFinite($difference) -or $difference -gt $sigmaTolerance) {
            $failed.Add("$case $field")
        }
    }
    foreach ($field in $fields) {
        $v = $errors[$field]
        $worst = [Array]::IndexOf($v, ($v | Measure-Object -Maximum).Maximum)
        [Array]::Sort($v)
        $limit = if ($limits.ContainsKey($field)) { $limits[$field] } else { $transferLimit }
        if ($v[-1] -gt $limit) { $failed.Add("$case $field at k=$($actual[$worst].k_mpc_inv)") }
        [pscustomobject]@{ Case=$case; Field=$field; MedianPct=100*$v[$count -shr 1]
            MaxPct=100*$v[-1]; WorstK=$actual[$worst].k_mpc_inv; LimitPct=100*$limit }
    }
    ++$tested
}
$casesPerFamily = 6
$expectedCases = if ($Family -eq 'all') { 2*$casesPerFamily } else { $casesPerFamily }
if ($tested -ne $expectedCases) { throw "Expected $expectedCases transfer cases" }
if ($failed.Count) { throw ("CAMB transfer mismatch in " + ($failed -join ', ')) }
