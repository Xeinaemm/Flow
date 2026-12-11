#Requires -Version 7.0
# End-to-end scalar transfers against CAMB 1.6.6. The executable is the
# only solver used here. All models and redshifts use the same cuts.
param(
    [string]$Flow = (Join-Path $PSScriptRoot $(if ($IsWindows) { '../bin/flow.exe' } else { '../bin/flow' })),
    [ValidateRange(1,256)][int]$Workers = 1,
    [ValidateSet('all','degenerate','hierarchy')][string]$Family = 'all',
    [string]$Output = (Join-Path $PSScriptRoot '../obj/camb-validation')
)
Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$Flow = (Resolve-Path -LiteralPath $Flow).Path
$null = New-Item -ItemType Directory -Force -Path $Output
$reference = Join-Path $PSScriptRoot 'reference'
$groups = @()
if ($Family -ne 'hierarchy') {
    $groups += Import-Csv (Join-Path $reference 'camb166_matter.dat') -Delimiter ' ' |
        Group-Object species,sum_mnu_ev,z
}
if ($Family -ne 'degenerate') {
    $groups += Import-Csv (Join-Path $reference 'camb166_hierarchy.dat') -Delimiter ' ' |
        Group-Object hierarchy,meff_sterile_ev,neff,species,sum_mnu_ev,z
}
$mead = Import-Csv (Join-Path $reference 'camb166_matter_mead.dat') -Delimiter ' '
$ini = @{}
foreach ($line in Get-Content (Join-Path $reference 'camb166_matter.ini')) {
    if ($line -match '^([a-zA-Z0-9_]+)\s*=\s*(\S+)') { $ini[$Matches[1]] = $Matches[2] }
}
$hubbleUnit = 100.0
$h = [double]$ini.hubble / $hubbleUnit
$powerUnit = $h * $h * $h
$logStep = 1.0 / [double]$ini.transfer_k_per_logint
$transferFields = 'k_h_mpc_inv','cdm','baryon','photon','nu','mass_nu','total',
                  'no_nu','total_de','weyl','v_cdm','v_b','v_b_minus_v_c'
# Fractional bounds. The table has six significant digits.
$transferLimit = 2.e-5
$limits = @{ v_b_minus_v_c=1.e-3; p_h=3.e-5; mead_h=2.e-4 }
$expectedSigma = @{
    'degenerate-0' = @(0.8111,0.4281); 'degenerate-2' = @(0.3392,0.3255)
    'normal-0' = @(0.8008,0.4245); 'normal-2' = @(0.3353,0.3225)
    'inverted-0' = @(0.8006,0.4244); 'inverted-2' = @(0.3352,0.3224)
    'sterile-0' = @(0.7360,0.3958); 'sterile-2' = @(0.3075,0.2971)
}
$sigmaRounding = 0.00006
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
    if ($includeMead -or $hierarchy -ne 'degenerate') {
        $sigma,$growth = $expectedSigma["$label-$z"]
        if ([Math]::Abs($actual[-1].gr_sigma-$sigma) -gt $sigmaRounding -or
            [Math]::Abs($actual[-1].gr_fsigma-$growth) -gt $sigmaRounding) {
            $failed.Add("$case sigma8 or f sigma8")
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
