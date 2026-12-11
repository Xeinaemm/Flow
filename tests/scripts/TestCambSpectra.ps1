#Requires -Version 7.0
# Run complete CMB bands with a fixed model while refining the primordial
# quadrature. PowerShell orchestrates the native executable and reads text.
param(
    [ValidateSet('linear','mead','normal','inverted','sterile','unlensed',
                 'de-cold','de-sound','de-ppf','de-table','de-cross','de-axion',
                 'quint-3500','quint-3000','quint-n3','quint-n4','quint-n2.5',
                 'scalar-flatsky','scalar-flatsky-bb','scalar-harmonic','bispectrum','local',
                 'scalar-primary-flat','scalar-primary-open','scalar-primary-closed',
                 'scalar-open','scalar-closed','scalar-slightclosed',
                 'scalar-open-wide','scalar-closed-wide','scalar-slightclosed-wide',
                 'tensor','tensor-heavy','tensor-open','tensor-closed','tensor-slightclosed','vector','magnetic')][string]$Reference = 'linear',
    [int[]]$Nodes,
    [switch]$CambGrid,
    [switch]$FromIni,
    [switch]$Gradients,
    [switch]$Radial,
    [switch]$IndependentGrids,
    [switch]$FitPeak,
    [switch]$ShowProgress,
    [ValidateRange(1,256)][int]$Workers = 1,
    [string]$Flow = (Join-Path $PSScriptRoot $(if ($IsWindows) { '../../bin/flow.exe' } else { '../../bin/flow' })),
    [string]$Output,
    [string]$PlanckData,
    [switch]$DiagnosticOnly
)
Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
. (Join-Path $PSScriptRoot 'CambReference.ps1')
$Flow = (Resolve-Path -LiteralPath $Flow).Path
if (!$Output) {
    $workspace = & (Join-Path $PSScriptRoot 'CambWorkspace.ps1')
    $Output = Join-Path $workspace 'results/spectra'
}
$null = [IO.Directory]::CreateDirectory($ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($Output))
$Output = (Resolve-Path -LiteralPath $Output).Path
$ini = @{}
foreach ($line in Get-Content (Join-Path $PSScriptRoot '../reference/camb.ini')) {
    if ($line -match '^([\w()]+)\s*=\s*(\S+)') { $ini[$Matches[1]] = $Matches[2] }
}
$runName = if ($FitPeak) { "$Reference-fit" } else { $Reference }
$scalarProfile = $Reference -like 'scalar-*' -or $Reference -in 'bispectrum','local'
$primaryOnly = $Reference -eq 'local' -or $Reference -like 'scalar-primary-*'
$spin = $Reference -in 'tensor','tensor-heavy','tensor-open','tensor-closed','tensor-slightclosed','vector','magnetic'
if ($FromIni) {
    if (!$CambGrid -or (!$scalarProfile -and !$spin -and $Reference -notin 'linear','mead','unlensed')) {
        throw 'Use -FromIni with -CambGrid and a pinned scalar, tensor or vector profile.'
    }
    $runName += '-ini'
}
if ($Gradients) {
    if (!(Test-CambGradientProfile $Reference)) { throw "No gradient fixture for $Reference" }
    $runName += '-gradients'
}
if ($Radial) {
    if ($Reference -ne 'local') { throw 'Radial kernel validation requires -Reference local.' }
    $runName += '-radial'
}
if ($spin -or $scalarProfile) {
    if (!$CambGrid -or $Nodes -or $PlanckData -or $IndependentGrids -or $FitPeak) {
        throw 'Use -CambGrid for these fixed bands, without custom grids, likelihoods or peak fitting.'
    }
    # The standalone spin profiles and scalar bands all
    # compare the complete output starting at ell=2.
    $last = 600
    $tensor = $Reference -like 'tensor*'
    $curved = $Reference -in 'tensor-open','tensor-closed','tensor-slightclosed'
    $omk = 0.
    $accuracy = $ini.accuracy_boost
    $mass = '0.06'
    $phase = if ($tensor) { 1200 } else { 2000 }
    $integrationCount = if ($tensor) { 1427 } else { 2281 }
    $multipoleCount = 71
    $sourceCount = if ($tensor) { 191 } else { 228 }
    $epochCount = if ($tensor) { 3265 } else { 1114 }
    if ($scalarProfile) {
        $profileGrid = Get-CambScalarGrid $Reference
        $omk = $profileGrid.OmK
        $last = $profileGrid.Last
        $phase = $profileGrid.Phase
        $accuracy = 1
        $multipoleCount = $profileGrid.Orders
        $integrationCount = $profileGrid.Modes
        $sourceCount = $profileGrid.Sources
        $epochCount = $profileGrid.Epochs
    } elseif ($Reference -like 'tensor-*') {
        $last = 100
        $phase = 500
        $accuracy = 1
        $multipoleCount = 37
        switch ($Reference) {
            'tensor-heavy' {
                $mass = '1.2'
                $integrationCount, $sourceCount, $epochCount = 321, 72, 2217
            }
            'tensor-open' {
                $omk = 0.05
                $integrationCount, $sourceCount, $epochCount = 321, 72, 2223
            }
            'tensor-closed' {
                $omk = -0.05
                $integrationCount, $sourceCount, $epochCount = 692, 76, 2224
            }
            'tensor-slightclosed' {
                $omk = -0.01
                $integrationCount, $sourceCount, $epochCount = 335, 88, 2224
            }
        }
    }
    $arguments = @('cmb','--power-law','--camb-grid','--points','--workers',$Workers,
        '--lmax',$last,'--max-k-eta',$phase,'--accuracy',$accuracy,
        '--hubble',$ini.hubble,'--omega-b',$ini.ombh2,'--omega-c',$ini.omch2,
        '--helium-y',$ini.helium_fraction,'--temperature',$ini.temp_cmb,
        '--tau',$ini.re_optical_depth,'--reionization-width',$ini.re_delta_redshift,
        '--neff','3.046','--primordial-as',$ini['scalar_amp(1)'],
        '--primordial-ns',$ini['scalar_spectral_index(1)'],'--primordial-pivot-scalar',$ini.pivot_scalar)
    if ($curved -or $scalarProfile) { $arguments += '--omk', $omk.ToString('R',[Globalization.CultureInfo]::InvariantCulture) }
    if ($scalarProfile) {
        $arguments += '--sum-mnu',$mass
        if ($primaryOnly) {
            $arguments += '--no-lensing'
        } else {
            $arguments += '--lens-lmax',$profileGrid.SourceLimit,'--lensing-method',$profileGrid.Method
        }
        if ($profileGrid.AccurateBB) { $arguments += '--accurate-bb' }
        if ($Reference -eq 'bispectrum') {
            $arguments += '--lensing-bispectrum','--bispectrum-slice','2,0,1,2','--bispectrum-odd'
        } elseif ($Reference -eq 'local') {
            $arguments += '--primordial-bispectrum'
        }
    } elseif ($tensor) {
        $arguments += '--tensor-only','--sum-mnu',$mass,'--primordial-at','1.05e-10',
                      '--primordial-nt','-0.00625','--primordial-pivot-tensor',$ini.pivot_tensor
    } else {
        $arguments += '--vectors','--sum-mnu','0'
        if ($Reference -eq 'magnetic') {
            $arguments += '--vector-shear','0','--magnetic-stress','-1'
        }
    }
    if ($FromIni) {
        $name = $Reference.Replace('-', '_')
        $profile = Join-Path $PSScriptRoot "../reference/camb_${name}.ini"
        $arguments = @('cmb','--ini',$profile,'--points','--workers',$Workers)
    }
    $lensCross = $scalarProfile -and !$primaryOnly
    if ($lensCross) { $arguments += '--lens-cross' }
    if ($Radial) { $arguments += '--bispectrum-alpha-beta' }
    if ($Gradients) { $arguments += '--lens-gradients' }
    if ($ShowProgress) { $arguments += '--progress' }
    $stem = Join-Path $Output "cmb-$runName-camb"
    $identity = & $Flow build-check | ConvertFrom-Json
    if ($LASTEXITCODE -or !$identity.passed) { throw 'Invalid Flow build' }
    [pscustomobject]@{ Build=$identity; Arguments=$arguments; Reference=$Reference } |
        ConvertTo-Json -Depth 6 | Set-Content -LiteralPath "$stem.config.json"
    & $Flow @arguments > "$stem.jsonl"
    if ($LASTEXITCODE) { throw "Projection failed for $Reference (exit $LASTEXITCODE)" }
    if ($Reference -in 'bispectrum','local') {
        $meta = Get-Content -LiteralPath "$stem.jsonl" | Where-Object { $_.StartsWith('{"event":"cmb_c_scalar",') } |
            ConvertFrom-Json
        $enabled = if ($Reference -eq 'local') { $meta.primordial_bispectrum } else { $meta.lensing_bispectrum }
        if (!$enabled -or $meta.l_sample_boost -ne 50) { throw 'Expected dense bispectrum sampling' }
        $triangles = & (Join-Path $PSScriptRoot 'CompareCambBispectrum.ps1') -Path "$stem.jsonl" -Reference $Reference
        $triangles | Export-Csv -LiteralPath (Join-Path $Output "cmb-$runName-triangles.csv")
    } else {
        $meta = Get-Content -LiteralPath "$stem.jsonl" -TotalCount 1 | ConvertFrom-Json
    }
    if ((($curved -or $scalarProfile) -and $meta.omk -ne $omk) -or !$meta.camb_grid -or $meta.max_k_eta -ne $phase -or $meta.lmax -ne $last -or
        $meta.ell_nodes -ne $multipoleCount -or $meta.k_nodes -ne $integrationCount -or
        $meta.source_k_nodes -ne $sourceCount -or $meta.source_time_nodes -ne $epochCount -or
        $meta.rows -ne 2*($last - 1)) {
        throw "Unexpected grid in $stem.jsonl"
    }
    if ($scalarProfile -and ($meta.lensing_model -ne 'linear' -or $meta.lens_lmax -ne $profileGrid.SourceLimit -or
        $meta.lensing_method -ne $profileGrid.Method -or $meta.accurate_bb -ne [int]$profileGrid.AccurateBB -or
        $meta.primary_only -ne [int]$primaryOnly -or
        $meta.lens_template -ne [int](!$primaryOnly -and $profileGrid.Method -eq 'curved'))) {
        throw "Unexpected remapping in $stem.jsonl"
    }
    $rows = & (Join-Path $PSScriptRoot 'CompareCamb.ps1') -Path "$stem.jsonl" -Reference $Reference -Cross:$lensCross -Gradients:$Gradients
    $rows | Export-Csv -LiteralPath (Join-Path $Output "cmb-$runName.csv")
    $rows
    if ($Radial) {
        $kernels = & (Join-Path $PSScriptRoot 'CompareCambRadial.ps1') -Path "$stem.jsonl"
        $kernels | Export-Csv -LiteralPath (Join-Path $Output "cmb-$runName-kernels.csv")
        $kernels
        foreach ($kernel in $kernels) {
            if (!$DiagnosticOnly -and $kernel.RmsPct -gt 0.01) { throw "Local $($kernel.Channel) radial mismatch" }
        }
    }
    if ($Reference -in 'bispectrum','local') {
        $triangles
        foreach ($column in $triangles) {
            if (!$DiagnosticOnly -and ($column.RmsPct -gt 0.01 -or $column.MedianPct -gt 0.01)) {
                throw "CAMB bispectrum $($column.Channel) differs by more than 0.01% in median or relative RMS"
            }
        }
    }
    # Vector output from CAMB has only six significant digits.
    # The lowest curved temperature mode is particularly sensitive to
    # radial integration near the observer. Check polarization separately.
    foreach ($row in $rows) {
        $maxPercent = if ($scalarProfile -and $profileGrid.Method -ne 'curved') {
            # Each pure-temperature gradient contains the primary TT term.
            # Apply its low-ell error bound to those three responses as well.
            if ($row.Channel -in 'tt','t_grad_t','grad_t_squared','grad_t_grad_t') { 0.0012 } else { 0.0008 }
        } elseif ($scalarProfile) {
            # The short lensing band makes BB cross zero. Keep a tight
            # median bound as well as a pointwise check near the crossing.
            switch ($row.Channel) {
                'bb' { if ($Reference -like '*-wide') { 0.001 } else { 0.1 } }
                { $_ -in 'ee','te' } { 0.008 }
                default { 0.0012 }
            }
        } elseif ($curved) {
            if ($row.Channel -in 'tt','te') { 0.008 } else { 0.001 }
        } elseif ($tensor) { 0.0002 } else { 0.001 }
        if (!$DiagnosticOnly -and $scalarProfile -and $row.MedianPct -gt 0.001) {
            throw "CAMB $Reference $($row.Channel) median differs by more than 0.001%"
        }
        if (!$DiagnosticOnly -and $row.MaxPct -gt $maxPercent) {
            throw "CAMB $Reference $($row.Channel) differs by more than $maxPercent%"
        }
    }
    return
}

$cross = $Reference -ne 'unlensed'
if ($CambGrid -and $Nodes) {
    throw 'The automatic CAMB grid requires a matched reference without -Nodes.'
}
if (!$CambGrid -and !$Nodes) {
    $Nodes = 2049,4097,8193
}
# Linear transfer functions at fixed k do not depend on other nodes.
# Nonlinear growth, by contrast, uses the entire matter grid at each epoch.
$reuse = !$CambGrid -and !$IndependentGrids -and $Reference -ne 'mead' -and $Nodes.Count -gt 1
$previous = 0
foreach ($n in $Nodes) {
    if ($n -lt 3 -or $n -gt 20000 -or $n % 2 -eq 0 -or $n -le $previous) {
        throw 'Use an increasing sequence of odd grid sizes between 3 and 19999.'
    }
    if ($previous -and ($n-1) % ($previous-1)) { $reuse = $false }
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
# An under-resolved run remains a sampling diagnostic.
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
if ($ShowProgress) { $arguments += '--progress' }
if ($Reference -in 'de-cold','de-sound','de-ppf') { $arguments += '--w0','-0.8','--wa','0.15' }
switch ($Reference) {
    'de-cold'  { $arguments += '--dark-energy','fluid','--cs2-lam','0' }
    'de-sound' { $arguments += '--dark-energy','fluid','--cs2-lam','0.08' }
    'de-ppf'   { $arguments += '--dark-energy','ppf' }
    'de-table' { $arguments += '--w-table',(Join-Path $PSScriptRoot '../reference/camb_dark_energy_fluid.dat'),'--cs2-lam','0.08' }
    'de-cross' { $arguments += '--w-table',(Join-Path $PSScriptRoot '../reference/camb_dark_energy_crossing.dat') }
    'de-axion' { $arguments += '--dark-energy','axion','--axion-w-n','0.5','--axion-zc','3000',
                               '--axion-fde-zc','0.05','--axion-theta-i','2.5' }
}
if ($FitPeak -and $Reference -notin 'quint-3500','quint-3000') {
    throw 'Only the two fitted quintessence profiles have a peak target.'
}
if ($Reference -like 'quint-*') {
    # Use the actual reference parameters to isolate field evolution from
    # peak fitting. With -FitPeak solve from the original CAMB starting point.
    $field = @{
        'quint-3500' = 'qfit'
        'quint-3000' = 'qfit2'
        'quint-n3'   = 'q3'
        'quint-n4'   = 'q4'
        'quint-n2.5' = 'qhalf'
    }[$Reference]
    $profiles = Join-Path $PSScriptRoot '../reference/camb_quintessence_background.dat'
    $row = Get-Content -LiteralPath $profiles | Where-Object { $_.StartsWith("$field ") }
    $values = $row.Split(' ')
    if ($values.Count -ne 9) { throw "Invalid quintessence reference for $field" }
    $arguments += '--dark-energy','quintessence','--quint-n',$values[1],'--quint-theta-i',$values[4]
    if ($FitPeak) {
        if ($Reference -eq 'quint-3500') {
            $arguments += '--quint-zc','3500','--quint-fde-zc','0.08'
        } else {
            $arguments += '--quint-zc','3000','--quint-fde-zc','0.05'
        }
    } else {
        $arguments += '--quint-f',$values[2],'--quint-m',$values[3]
    }
}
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
if ($FromIni) {
    $profile = Join-Path $PSScriptRoot '../reference/camb.ini'
    $arguments = @('cmb','--ini',$profile,'--points','--workers',$Workers,'--lmax',$maxEll)
    if ($Reference -ne 'mead') { $arguments += '--linear' }
    if ($cross) { $arguments += '--lens-cross' } else { $arguments += '--alens','0' }
    if ($ShowProgress) { $arguments += '--progress' }
    # The file gives omega_nu h^2 directly. Its mass equivalent is close
    # to, but distinct from, the rounded mass in the command-line profile.
    $history = & $Flow cmb --ini $profile --history-only | ConvertFrom-Json
    if ($LASTEXITCODE -or $history.nu_hierarchy -ne 'explicit' -or
        $history.omega_nu_massive_today -ne [double]$ini.omnuh2) {
        throw "Unexpected neutrino density in $profile"
    }
    $massEv = $history.sum_mnu_ev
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
if ($reuse) {
    $sweep = $arguments + @('--k-nodes',($Nodes -join ','))
    $next = 0
    $writer = $null
    try {
        # Split on each grid header. Never parse and re-encode spectrum values
        # through PowerShell's binary64 JSON type.
        & $Flow @sweep | ForEach-Object {
            if ($_.StartsWith('{"event":"cmb_c_scalar",')) {
                if ($writer) { $writer.Dispose() }
                $n = ($_ | ConvertFrom-Json).k_nodes
                if ($next -ge $Nodes.Count -or $n -ne $Nodes[$next]) {
                    throw "Unexpected grid with $n k samples"
                }
                $next++
                $stem = Join-Path $Output "cmb-$runName-$n"
                [pscustomobject]@{ Build=$identity; Arguments=$sweep; Reference=$Reference; Nodes=$n } |
                    ConvertTo-Json -Depth 4 | Set-Content -LiteralPath "$stem.config.json" -Encoding utf8NoBOM
                $writer = [IO.StreamWriter]::new("$stem.jsonl")
            }
            if (!$writer) { throw 'Missing CMB grid header' }
            $writer.WriteLine($_)
        }
        if ($LASTEXITCODE -or $next -ne $Nodes.Count) {
            throw "Incomplete nested CMB run for $Reference after $next grids (exit $LASTEXITCODE)"
        }
    } finally {
        if ($writer) { $writer.Dispose() }
    }
}
foreach ($n in $grids) {
    $stem = Join-Path $Output "cmb-$runName-$n"
    $path = "$stem.jsonl"
    if (!$reuse) {
        $command = $arguments
        if (!$CambGrid) { $command += '--k-nodes',$n }
        [pscustomobject]@{ Build=$identity; Arguments=$command; Reference=$Reference } |
            ConvertTo-Json -Depth 4 | Set-Content -LiteralPath "$stem.config.json" -Encoding utf8NoBOM
        Write-Verbose "Projecting $Reference with $n k samples"
        & $Flow @command > $path
        if ($LASTEXITCODE) { throw "CMB projection failed for $Reference at $n nodes (exit $LASTEXITCODE)" }
    }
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
    if ($Reference -like 'quint-*' -and
        ($meta.dark_energy_model -ne 'quintessence' -or
         $meta.quint_n -ne [double]$values[1] -or
         $meta.quint_log_points -ne [int]$values[7] -or
         $meta.quint_linear_points -ne [int]$values[8])) {
        throw "Unexpected quintessence background in $path"
    }
    if ($meta.k_nodes -ne $n -or $meta.lmax -ne $maxEll -or $meta.sum_mnu_ev -ne $massEv -or
        $meta.acoustic_grid -ne [int](!$CambGrid) -or $meta.rows -ne 2*($maxEll-1) -or
        $meta.limber_phi_lmin -ne $limberStart -or
        $meta.accuracy -ne [double]$ini.accuracy_boost -or
        $meta.lens_lmax -ne [int]$ini.l_max_scalar -or
        $meta.lens_template -ne [int]($cross -or $CambGrid)) {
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
$rows | Export-Csv -LiteralPath (Join-Path $Output "cmb-$runName.csv")
if ($scores.Count) { $scores | Export-Csv -LiteralPath (Join-Path $Output "cmb-$runName-pr3.csv") }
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
$rows
if ($failures.Count -and !$DiagnosticOnly) {
    throw ("CAMB $Reference comparison failed for " + ($failures -join ', '))
}
