#Requires -Version 7.0
# Run complete CMB bands with a fixed model while refining the primordial
# quadrature. PowerShell orchestrates the native executable and reads text.
param(
    [ValidateSet('linear','mead','normal','inverted','sterile','unlensed','saved')][string]$Reference = 'linear',
    [int[]]$Nodes,
    [switch]$CambGrid,
    [ValidateRange(1,256)][int]$Workers = 1,
    [string]$Flow = (Join-Path $PSScriptRoot $(if ($IsWindows) { '../bin/flow.exe' } else { '../bin/flow' })),
    [string]$Output = (Join-Path $PSScriptRoot '../obj/camb-validation'),
    [string]$PlanckData,
    [switch]$DiagnosticOnly
)
Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
. (Join-Path $PSScriptRoot 'CambReference.ps1')
$Flow = (Resolve-Path -LiteralPath $Flow).Path
$null = New-Item -ItemType Directory -Force -Path $Output
$Output = (Resolve-Path -LiteralPath $Output).Path
$ini = @{}
foreach ($line in Get-Content (Join-Path $PSScriptRoot 'reference/camb166.ini')) {
    if ($line -match '^([\w()]+)\s*=\s*(\S+)') { $ini[$Matches[1]] = $Matches[2] }
}
$saved = $Reference -eq 'saved'
$cross = $Reference -notin 'unlensed','saved'
if ($CambGrid -and ($saved -or $Nodes)) {
    throw 'The automatic CAMB grid requires a matched reference without -Nodes.'
}
if (!$CambGrid -and !$Nodes) {
    $Nodes = if ($saved) { 9,33,129,257,513,1025,2049,4097,8193,16385 } else { 2049,4097,8193 }
}
$previous = 0
foreach ($n in $Nodes) {
    if ($n -lt 3 -or $n -gt 20000 -or $n % 2 -eq 0 -or $n -le $previous) {
        throw 'Use an increasing sequence of odd grid sizes between 3 and 19999.'
    }
    $previous = $n
}
$maxEll = 2508
$effectiveSpecies = 3.046
$massEv = 0.06
$neutrinos = @('--massive-neutrinos',$ini.massive_neutrinos)
if ($Reference -in 'normal','inverted','sterile') {
    $massEv = 0.12
    $hierarchy = if ($Reference -eq 'sterile') { 'normal' } else { $Reference }
    $neutrinos = @('--nu-hierarchy',$hierarchy)
    if ($Reference -eq 'sterile') {
        $effectiveSpecies = 3.344
        $sterileMassEv = 0.30
        $neutrinos += '--meff-sterile',$sterileMassEv
    }
}
# Regression bounds in percent for the matched spectra over ell=30..2508.
# A saved or under-resolved run remains a sampling diagnostic.
$validatedGrids = 2049,4097,8193
$medianLimit = @{ tt=.04; ee=.04; bb=.07; te=.02; phi_phi=.06; phi_t=.03; phi_e=.01 }
$maxLimit = @{ tt=.20; ee=.12; bb=.15; te=.08; phi_phi=.12; phi_t=1.; phi_e=.10 }
if ($Reference -eq 'unlensed') { $maxLimit.tt = .30 }
$refinedStepLimit = .001
if ($CambGrid) {
    $medianLimit = @{ tt=.002; ee=.002; bb=.003; te=.002; phi_phi=.005; phi_t=.001; phi_e=.001 }
    $maxLimit = @{ tt=.02; ee=.02; bb=.02; te=.01; phi_phi=.02; phi_t=.005; phi_e=.005 }
}
$failures = [Collections.Generic.List[string]]::new()
# Replay must reproduce the direct score exactly. The comparison with a
# separate evaluation of CAMB's text columns allows numerical differences.
$scoreLimit = if ($CambGrid) { .05 } else { .35 }
$scores = [Collections.Generic.List[object]]::new()
$arguments = @('cmb','--power-law','--points','--workers',$Workers,'--lmax',$maxEll,
    '--hubble',$ini.hubble,'--omega-b',$ini.ombh2,'--omega-c',$ini.omch2,
    '--helium-y',$ini.helium_fraction,'--temperature',$ini.temp_cmb,
    '--tau',$ini.re_optical_depth,'--reionization-width',$ini.re_delta_redshift,
    '--sum-mnu',$massEv,'--neff',$effectiveSpecies,
    '--primordial-as',$ini['scalar_amp(1)'],'--primordial-ns',$ini['scalar_spectral_index(1)'],
    '--primordial-pivot-scalar',$ini.pivot_scalar) + $neutrinos
if ($saved) {
    # Preserve the original linear log grid and the 20-multipole remapping
    # margin. The settings that generated the archived target are incomplete.
    $originalPadding = 20
    $arguments += '--k-min','0.0001','--k-max','0.5','--lens-lmax',($maxEll + $originalPadding)
} else {
    # results.f90 turns off limber_windows when no source windows exist.
    # In this branch cmbmain.f90 uses ell > 400 sqrt(AccuracyBoost).
    if ([int]$ini.num_redshiftwindows -ne 0) { throw 'Expected a CMB-only reference' }
    $limberScale = 400
    $limberStart = 1 + [Math]::Floor($limberScale * [Math]::Sqrt([double]$ini.accuracy_boost))
    $arguments += '--lens-lmax',$ini.l_max_scalar,'--accuracy',$ini.accuracy_boost
    if ($CambGrid) {
        $arguments += '--camb-grid','--max-k-eta',$ini.k_eta_max_scalar
    } else {
        $arguments += '--k-min','0.000007','--k-max','1.27','--acoustic-grid','--limber-phi-lmin','auto'
    }
    if ($cross) { $arguments += '--lens-cross','--lens-template' }
    if ($Reference -eq 'mead') { $arguments += '--halofit-model','mead2020' }
    if ($Reference -eq 'unlensed') { $arguments += '--alens','0' }
}
if ($PlanckData) {
    if (!$cross) { throw 'Use a matched lensed reference for PR3 validation.' }
    $likelihood = @('--planck-pr3','--planck-data',(Resolve-Path -LiteralPath $PlanckData).Path)
    $arguments += $likelihood
    $referenceScore = Get-CambReferenceScore $Flow $Reference $Output $likelihood $maxEll
}
$paths = [Collections.Generic.List[string]]::new()
$identity = & $Flow build-check | ConvertFrom-Json
if ($LASTEXITCODE -or !$identity.passed) { throw 'Invalid Flow build' }
$grids = if ($CambGrid) { 'camb' } else { $Nodes }
foreach ($n in $grids) {
    $stem = Join-Path $Output "cmb-$Reference-$n"
    $path = "$stem.jsonl"
    $command = $arguments
    if (!$CambGrid) { $command += '--k-nodes',$n }
    [pscustomobject]@{ Build=$identity; Arguments=$command; Reference=$Reference } |
        ConvertTo-Json -Depth 4 | Set-Content -LiteralPath "$stem.config.json" -Encoding utf8NoBOM
    Write-Verbose "Projecting $Reference with $n k samples"
    & $Flow @command > $path
    if ($LASTEXITCODE) { throw "CMB projection failed for $Reference at $n nodes (exit $LASTEXITCODE)" }
    $header = Get-Content -LiteralPath $path -TotalCount 2
    $meta = $header[0] | ConvertFrom-Json
    if ($CambGrid) {
        $n = $meta.k_nodes
        # Pinned transfer, source and time grids for the reference cosmology.
        $referenceMass = $Reference -in 'linear','mead','unlensed'
        $expectedTransferNodes = 6590
        $expectedSourceNodes = 654
        $expectedTimeNodes = 1461
        $expectedEllNodes = 167
        $expectedMatterNodes = if ($Reference -eq 'mead') { 667 } else { 0 }
        if (!$meta.camb_grid -or $meta.max_k_eta -ne [double]$ini.k_eta_max_scalar -or
            $meta.ell_nodes -ne $expectedEllNodes -or $meta.accurate_bb -or
            $meta.matter_k_nodes -ne $expectedMatterNodes -or
            $meta.source_k_nodes -lt 2 -or $meta.source_k_nodes -ge $n -or
            $meta.source_time_nodes -lt 2 -or
            ($referenceMass -and ($n -ne $expectedTransferNodes -or
                                  $meta.source_k_nodes -ne $expectedSourceNodes -or
                                  $meta.source_time_nodes -ne $expectedTimeNodes))) {
            throw "Unexpected CAMB sample grid in $path"
        }
    }
    if ($meta.k_nodes -ne $n -or $meta.lmax -ne $maxEll -or $meta.sum_mnu_ev -ne $massEv -or
        $meta.acoustic_grid -ne [int](!$saved -and !$CambGrid) -or $meta.rows -ne 2*($maxEll-1) -or
        (!$saved -and ($meta.limber_phi_lmin -ne $limberStart -or
                       $meta.accuracy -ne [double]$ini.accuracy_boost -or
                       $meta.lens_lmax -ne [int]$ini.l_max_scalar -or
                       $meta.lens_template -ne [int]($cross -or $CambGrid)))) {
        throw "Unexpected projection settings in $path"
    }
    if ($PlanckData) {
        $replay = & $Flow cmb --score-spectra $path @likelihood
        if ($LASTEXITCODE -or $replay -cne $header[1]) { throw "PR3 score replay mismatch for $path" }
        $score = ($replay | ConvertFrom-Json).log_likelihood
        if ($null -eq $score.gr.total -or ![double]::IsFinite($score.gr.total) -or
            $score.gr.total -ne $score.lqc.total) {
            throw "Inconsistent analytic power-law likelihood in $path"
        }
        $delta = $score.gr.total - $referenceScore.total
        $scores.Add([pscustomobject]@{
            Nodes=$n; Reference=$Reference; LogLike=$score.gr.total
            ReferenceLogLike=$referenceScore.total; Difference=$delta
            CommanderDelta=$score.gr.components.commander - $referenceScore.components.commander
            SimAllDelta=$score.gr.components.simall - $referenceScore.components.simall
            LensingDelta=$score.gr.components.lensing - $referenceScore.components.lensing
            PlikDelta=$score.gr.components.plik - $referenceScore.components.plik
        })
        if (($CambGrid -or $n -in $validatedGrids) -and [Math]::Abs($delta) -gt $scoreLimit) {
            $failures.Add("PR3 score at $n nodes differs by $delta")
        }
    }
    $paths.Add($path)
}
$rows = & (Join-Path $PSScriptRoot 'CompareCamb.ps1') -Path $paths.ToArray() -Reference $Reference -Cross:$cross
$rows | Export-Csv -LiteralPath (Join-Path $Output "cmb-$Reference.csv")
if ($scores.Count) { $scores | Export-Csv -LiteralPath (Join-Path $Output "cmb-$Reference-pr3.csv") }
if (!$saved) {
    foreach ($row in $rows) {
        $key = $row.Channel
        if (!$CambGrid -and $row.Nodes -notin $validatedGrids) { continue }
        if ($row.MedianPct -gt $medianLimit[$key] -or $row.MaxPct -gt $maxLimit[$key]) {
            $failures.Add("$key at $($row.Nodes) nodes (median $($row.MedianPct)%, max $($row.MaxPct)% at ell=$($row.WorstEll))")
        }
        # The step is defined only for consecutive refinements. Crosses
        # involving the oscillatory lens transfer converge more slowly.
        if ($row.Nodes -eq 8193 -and 4097 -in $Nodes -and $key -notin 'phi_t','phi_e' -and
            $row.MedianStepPct -gt $refinedStepLimit -and
            $Nodes[[Array]::IndexOf($Nodes,8193)-1] -eq 4097) {
            $failures.Add("$key changed by $($row.MedianStepPct)% at the finest refinement")
        }
    }
}
$rows
if ($failures.Count -and !$DiagnosticOnly) {
    throw ("CAMB $Reference comparison failed for " + ($failures -join ', '))
}
