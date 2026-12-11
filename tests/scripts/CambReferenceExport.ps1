#Requires -Version 7.0
<#
.SYNOPSIS
Compute every CAMB table from the retained INI profiles and input data.
.DESCRIPTION
The reference build starts this script once after preparing a fresh shared library.
Each internal worker runs one group so CAMB global state never leaks between groups.
#>
[CmdletBinding()]
param(
    [Parameter(Mandatory)][string]$Workspace,
    [Parameter(DontShow)][string]$Profile
)
Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$reference = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../reference')).Path
$Workspace = (Resolve-Path -LiteralPath $Workspace).Path
$runtime = Join-Path $Workspace 'camb-master/camb'
$record = Join-Path $runtime 'reference.json'
$metadata = Get-Content -LiteralPath $record -Raw | ConvertFrom-Json -AsHashtable
$template = 'HighLExtrapTemplate_lenspotentialCls.dat'
$libraryName = if ($IsWindows) { 'cambdll.dll' } else { 'libcambdll.so' }
$library = Join-Path $runtime $libraryName
if ((Get-FileHash -LiteralPath $library).Hash -ne $metadata.sha256 -or
    (Get-FileHash -LiteralPath (Join-Path $runtime $template)).Hash -ne $metadata.template_sha256) {
    throw 'The reference library or template changed. Run a clean CAMB reference build.'
}

# The INI profiles and these fixed test inputs share tests/reference with
# generated controls. Never overwrite them with results from a previous run.
$inputTables = @(
    'camb_dark_energy_crossing.dat', 'camb_dark_energy_fluid.dat', 'camb_precision_primordial.dat',
    'camb_epoch_times.dat', 'camb_evolution_times.dat', 'camb_windows_bias.dat', 'camb_windows_convergence.dat'
)

# Only these results are published from the CAMB workers.
$tables = [ordered]@{
    Math         = 'bjl', 'wigner', 'neutrino'
    History      = 'evolution', 'epochs', 'recfast', 'recfast_epochs', '21cm_spin', 'reionization'
    Matter       = 'matter', 'matter_grid', 'matter_sigma', 'matter_growth', 'matter_mead', 'matter_cb', 'hierarchy'
    Line         = '21cm_transfer', '21cm_transfer_fractional'
    Windows      = 'windows', 'windows_limber', 'windows_tabulated', 'windows_21cm',
    'windows_21cm_fractional', 'windows_21cm_reionization',
    'windows_21cm_reionization_fractional', 'windows_21cm_nonlinear', 'sampling_windows'
    Spin         = 'spin_cls', 'tensor_curved_cls', 'tensor_heavy_cls'
    Scalar       = 'camb', 'unlensed', 'sampling', 'sampling_axes', 'sampling_matter', 'sampling_angular',
    'remap', 'remap800', 'gradient800'
    Geometry     = 'scalar_primary_cls', 'scalar_open_cls', 'scalar_closed_cls', 'scalar_slightclosed_cls',
    'scalar_open_wide_cls', 'scalar_closed_wide_cls', 'scalar_slightclosed_wide_cls',
    'scalar_flatsky_cls', 'scalar_flatsky_bb_cls', 'scalar_harmonic_cls'
    Hierarchy    = 'hierarchy_cls'
    DarkEnergy   = 'dark_energy', 'dark_energy_cls'
    Quintessence = 'quintessence', 'quintessence_background', 'quintessence_cls'
    Bispectrum   = 'bispectrum', 'bispectrum_cls', 'local', 'local_cls', 'local_radial'
}
$maxCmbEll = 2508
$angularFields = 'tt', 'ee', 'bb', 'te', 'pp', 'tp', 'ep'
$primaryFields = 'tt', 'ee', 'te'
$transferFields = 'k_h_mpc_inv cdm baryon photon nu mass_nu total no_nu total_de weyl v_cdm v_b v_b_minus_v_c psi_n phi_n'
$evolutionHeader = 'model k eta a H cdm baryon total total_de k2_weyl growth T E phi'
$culture = [Globalization.CultureInfo]::InvariantCulture

function Get-TableName([string]$Name) {
    if ($Name -eq 'camb') { return 'camb.dat' }
    return "camb_$Name.dat"
}

function Write-Control([string]$Name, [string[]]$Rows) {
    if ($Name -notin $tables[$Profile] -or $Rows.Count -lt 2) { throw "Invalid $Profile table '$Name'" }
    $file = Get-TableName $Name
    [IO.File]::WriteAllText($file, ($Rows -join "`n") + "`n", [Text.Encoding]::ASCII)
    Write-Host "$file ($($Rows.Count) lines)"
}

function New-Profile([string]$Name, [hashtable]$Settings, [string]$Base = 'camb.ini') {
    $text = [IO.File]::ReadAllText((Join-Path $reference $Base))
    foreach ($key in $Settings.Keys) {
        $pattern = '(?im)^[ \t]*' + [regex]::Escape($key) + '[ \t]*=.*$'
        $line = "$key = $($Settings[$key])"
        if ($text -match $pattern) { $text = $text -replace $pattern, $line }
        else { $text += "`n$line" }
    }
    [IO.File]::WriteAllText("$Name.ini", $text.TrimEnd() + "`n", [Text.Encoding]::ASCII)
}

function New-LinearProfile([string]$Name, [hashtable]$Settings = @{}) {
    $Settings.do_nonlinear = 0
    New-Profile $Name $Settings
}

function Get-IniCount([string]$Name, [string]$Key) {
    $text = [IO.File]::ReadAllText("$Name.ini")
    $matches = [regex]::Matches($text, "(?im)^[ \t]*$Key[ \t]*=[ \t]*(\d+)[ \t]*(?:[#!].*)?\r?$")
    if ($matches.Count -ne 1) { throw "Expected one explicit $Key in $Name.ini" }
    return [int]$matches[0].Groups[1].Value
}

# The native matrices are column-major. Retain the raw profile dumps as
# well as the small, named-column tables used by the standalone tests.
function Export-AngularGrid($Model, [string]$Name, [int]$Mode = 0, [int]$Windows = 0) {
    $grid = [CambReference+AngularGrid]::new($Model.Data, $Mode, $Windows)
    $grid.Save("$Name-transfer.bin")
    Write-Host "$Name sources=$($grid.Sources) modes=$($grid.K.Length) orders=$($grid.Ell.Length)"
    return $grid
}

function Get-Spectrum($Model, [string]$Name, [int]$Last, [switch]$Tensor, [switch]$Gradients) {
    $Model.Calculate($false)
    $band = [CambReference+Spectra]::new($Model.Data, $Last, $Tensor, $Gradients)
    $rows = for ($ell = 2; $ell -le $Last; ++$ell) {
        $s = 4 * $ell
        $p = 3 * $ell
        $values = $band.Plain[$s..($s + 3)]
        if (!$Tensor) { $values += $band.Lens[$p..($p + 2)] + $band.Lensed[$s..($s + 3)] }
        "$ell $([CambReference]::Row($values))"
    }
    [IO.File]::WriteAllLines("$Name-target.dat", [string[]]$rows)
    return $band
}

function Export-Band([string]$Name, [int]$Last, [switch]$Tensor, [switch]$Transfer, [switch]$Gradients) {
    $model = [CambReference+Model]::new("$Name.ini")
    try {
        $band = Get-Spectrum $model $Name $Last -Tensor:$Tensor -Gradients:$Gradients
        if ($Transfer) { $null = Export-AngularGrid $model $Name ([int]$Tensor.IsPresent * 2) }
        return $band
    }
    finally { $model.Dispose() }
}

function Write-Bands([string]$Table, [Collections.IDictionary]$Bands, [int]$Last,
    [ValidateSet('Lensed', 'Primary', 'Spin')]$Kind = 'Lensed') {
    $fields = switch ($Kind) {
        'Lensed' { $angularFields }
        'Primary' { $primaryFields }
        'Spin' { $angularFields[0..3] }
    }
    $columns = foreach ($key in $Bands.Keys) {
        if ($Kind -eq 'Lensed' -and $Bands[$key].LensedLimit -lt $Last) { throw "Insufficient lensed band for $key" }
        foreach ($field in $fields) { "$($key)_$field" }
    }
    $rows = for ($ell = 2; $ell -le $Last; ++$ell) {
        $s = 4 * $ell
        $p = 3 * $ell
        $values = foreach ($band in $Bands.Values) {
            switch ($Kind) {
                'Primary' { $band.Plain[$s, ($s + 1), ($s + 3)] }
                'Spin' { $band.Plain[$s..($s + 3)] }
                'Lensed' { $band.Lensed[$s..($s + 3)] + $band.Lens[$p..($p + 2)] }
            }
        }
        "$ell $([CambReference]::Row($values))"
    }
    Write-Control $Table (@("ell $($columns -join ' ')") + $rows)
}

function Export-Math {
    $orders = 0, 1, 2, 3, 4, 5, 6, 7, 10, 20, 40, 100, 500, 700, 1000, 2000, 3000, 4000
    $samples = .001, .12, .27, .39, .45, .6, .77, 1.56, 2.1, 4.8, 6.6, 8.52, 10.352, 13.684, 24.465, 107.06, 511.52
    $rows = foreach ($ell in $orders) {
        $turning = ($ell + .5), ($ell * .5), ([Math]::Max(1, $ell - 5)), ($ell + 4.3), ($ell * 2.35), 10000
        foreach ($x in $samples + $turning) {
            [CambReference]::Row(@($ell, $x, [CambReference]::SphericalBessel($ell, $x)))
        }
    }
    Write-Control 'bjl' (@('ell x j_ell') + $rows)

    $cases = @(
        @(0, 0, 0, 0), @(0, 5, 0, -1), @(1, 1, 1, 0), @(2, 2, 0, 2), @(2, 2, 0, 0),
        @(3, 6, 0, 2), @(7, 6, -3, 4), @(18, 21, 0, 2), @(24, 24, 9, -9),
        @(88, 41, -35, -16), @(135, 303, 0, 2), @(307, 295, 250, -289), @(570, 799, 0, 2),
        @(2018, 2007, 0, 2), @(8000, 7999, 0, 2)
    )
    $rows = foreach ($case in $cases) {
        $l2, $l3, $m2, $m3 = $case
        $first = [Math]::Max([Math]::Abs($l2 - $l3), [Math]::Abs($m2 + $m3))
        $last = $l2 + $l3
        $values = [double[]]::new($last - $first + 1)
        [CambReference]::ThreeJs($values, [ref]$l2, [ref]$l3, [ref]$m2, [ref]$m3)
        $orders = if ($values.Count -le 15) { $first..$last } else {
            $middle = [int](($first + $last) / 2)
            $first, ($first + 1), ($first + 2), ($middle - 1), $middle, ($middle + 1), ($last - 2), ($last - 1), $last
        }
        foreach ($l1 in $orders) {
            [CambReference]::Row(@($l2, $l3, $m2, $m3, $l1, $values[$l1 - $first]))
        }
    }
    $header = '# CAMB MathUtils.GetThreeJs.  m1 = -m2-m3', '# l2 l3 m2 m3 l1 coefficient'
    Write-Control 'wigner' ($header + $rows)

    # Cover both sides of the independent density/pressure and derivative fits.
    $massRatios = .001, .01, .299, .3, .301, .35, .419, .42, .421, .5, 1, 2, 5, 10, 20, 50, 69.9, 70, 70.1, 350
    $rows = foreach ($ratio in $massRatios) {
        [CambReference]::Row([CambReference]::NeutrinoMoments($ratio))
    }
    Write-Control 'neutrino' (@('am rho pressure drho_dln_a inverse_am') + $rows)
}

function Export-Recombination {
    $times = [double[]][IO.File]::ReadAllLines('camb_evolution_times.dat')
    $indices = 0, 300, 500, 630, 762, 800, 850, 870, 900, 1000, 1200, 1500, 2000, 2400, 2910, 2950, 3200, 3999
    $profiles = [ordered]@{
        standard    = @{}
        uncorrected = @{ RECFAST_He_rate_correction = 'F' }
        refined     = @{ RECFAST_nz = 4092 }
    }
    $rows = foreach ($name in $profiles.Keys) {
        New-LinearProfile "recfast_$name" $profiles[$name]
        $model = [CambReference+Model]::new("recfast_$name.ini")
        try {
            $model.Calculate($true)
            $gas = [CambReference]::ThermalHistory($model.Data, $times[$indices])
            for ($i = 0; $i -lt $indices.Count; ++$i) {
                $start = 9 * $i
                $values = @($times[$indices[$i]]) + $gas[$start..($start + 4)]
                "$name $($indices[$i]) " + [CambReference]::Row($values)
            }
        }
        finally { $model.Dispose() }
    }
    Write-Control 'recfast' (@('profile index eta_Mpc xe opacity visibility cs2 T_b_K') + $rows)

    $model = [CambReference+Model]::new('history.ini')
    try {
        $model.SetHierarchy(3, 0, 0, 0, 3.046)
        $model.Calculate($true)
        $row = [CambReference]::Row([CambReference]::RecombinationEpochs($model.Data))
        Write-Control 'recfast_epochs' @('z_star z_drag r_star_Mpc r_drag_Mpc theta_star k_D_Mpc_inv eta0_Mpc', $row)
    }
    finally { $model.Dispose() }

    $model = [CambReference+Model]::new('camb_21cm_transfer.ini')
    try {
        $model.Calculate($true)
        $rows = foreach ($gas in @(@(39, 35, .0002), @(50, 51, .00025), @(99, 180, .0004), @(250, 512, .0008))) {
            [CambReference]::Row([CambReference]::SpinResponse($model.Data, $gas[0], $gas[1], $gas[2]))
        }
        Write-Control '21cm_spin' (@('z T_b_K xe T_s_K driver_Mpc_inv rate_Mpc_inv source') + $rows)
    }
    finally { $model.Dispose() }
}

function Export-Reionization {
    $cases = [ordered]@{
        tanh        = @{}
        exponential = @{ reionization_model = 'ExpReionization' }
        cpl         = @{ w = -.85; wa = .3 }
        open        = @{ w = -.9; wa = .15; omk = .05 }
        broad       = @{ re_delta_redshift = 2.5 }
        smooth      = @{ reionization_model = 'ExpReionization'; reion_redshift_complete = 5.8; reion_exp_power = 1.5 }
    }
    foreach ($kind in 'tanh', 'exponential') {
        $modelName = if ($kind -eq 'tanh') { 'TanhReionization' } else { 'ExpReionization' }
        $cases["$($kind)_fixed"] = @{ reionization_model = $modelName; re_use_optical_depth = 'F'; re_redshift = 8 }
        $cases["$($kind)_partial"] = @{
            reionization_model = $modelName; re_use_optical_depth = 'F'; re_redshift = 8; re_ionization_frac = .8
        }
        $cases["$($kind)_no_helium"] = @{ reionization_model = $modelName; include_helium_fullreion = 'F' }
        $cases["$($kind)_helium"] = @{
            reionization_model = $modelName; re_helium_redshift = 4.2
            re_helium_delta_redshift = .7; re_helium_redshiftstart = 5.2
        }
    }
    $rows = foreach ($case in $cases.Keys) {
        $settings = $cases[$case]
        $settings.accuracy_boost = 1
        New-LinearProfile "reion_$case" $settings
        $model = [CambReference+Model]::new("reion_$case.ini")
        try {
            if ($case -notin 'tanh', 'exponential', 'cpl') { $model.SetHierarchy(3, 0, 0, 0, 3.046) }
            $model.Calculate($true)
            "$case " + [CambReference]::Row([CambReference]::Reionization($model.Data))
        }
        finally { $model.Dispose() }
    }
    Write-Control 'reionization' (@('profile midpoint_z integrated_tau') + $rows)
}

function Export-History {
    # Thermal output is xe, opacity, visibility, cs2, T_b and four derivatives.
    # Integrate through every supplied time, including those between test rows.
    $modes = [double[]]@(.001, .01, .03, .07, .12, .17, .22, .35, .5)
    $samples = 630, 745, 800, 825, 850, 870, 880, 900, 930, 960, 1000, 1500, 2400, 2910
    $width = [CambReference]::EvolutionWidth
    $transfers = [CambReference]::TransferFields
    $thermalWidth = 9
    New-LinearProfile 'history'
    Export-Recombination
    Export-Reionization
    foreach ($axis in 'evolution', 'epoch') {
        $times = [double[]][IO.File]::ReadAllLines("camb_$($axis)_times.dat")
        if ($axis -eq 'epoch') {
            # Include the largest source mode when initializing thermal sampling.
            $modes = [double[]]@(.12, 1.272043824879235)
        }
        $model = [CambReference+Model]::new('history.ini')
        try {
            $model.Calculate($true)
            $values = [CambReference]::Evolution($model.Data, $modes, $times)
            $thermal = [CambReference]::ThermalHistory($model.Data, $times)
        }
        finally { $model.Dispose() }
        if ($axis -eq 'evolution') {
            $rows = for ($i = 0; $i -lt $modes.Length; ++$i) {
                foreach ($j in $samples) {
                    $start = ($i * $times.Length + $j) * $width
                    $derivative = $j * $thermalWidth + 5
                    $row = @($j, $modes[$i], $times[$j]) + $values[$start..($start + $width - 1)] +
                    $thermal[$derivative..($derivative + 3)]
                    [CambReference]::Row($row)
                }
            }
            $header = 'i k eta k_h cdm baryon photon nu mass_nu total no_nu total_de Weyl v_cdm v_b v_b_minus_v_c psi_n phi_n ' +
            'a eta_k H growth v_g pi_g E_2 v_r T_source E_source phi_source dopacity ddopacity dvis ddvis'
            Write-Control 'evolution' (@($header) + $rows)
        }
        else {
            $rows = for ($j = 0; $j -lt $times.Length; ++$j) {
                $m = $j * $width
                $v = $m + $transfers
                $t = $j * $thermalWidth
                $row = @($times[$j], $thermal[$t + 1], $thermal[$t + 2]) + $thermal[($t + 5)..($t + 8)] +
                @($values[$v], $values[$m + 6], $values[$v + 3]) + $values[($v + 8)..($v + 10)] +
                @($thermal[$t], $thermal[$t + 4], $thermal[$t + 3])
                [CambReference]::Row($row)
            }
            $header = '# eta_Mpc opacity visibility dopacity ddopacity dvisibility ddvisibility a delta_tot growth T_source E_source phi_source xe T_b_K cs2'
            Write-Control 'epochs' (@($header) + $rows)
        }
    }
}

# CAMB stores transfer and sigma rows at descending redshift. Power arrays
# use the opposite epoch order. Wave number is the contiguous power index.
function Get-RegularPower($Model, $Grid, [int]$Column) {
    $reducedHubble = .674
    $minimum = [double][single]0.0001
    $step = [double][single]0.02
    $count = 1 + [int][Math]::Floor([Math]::Log($Grid.K[-1] / $reducedHubble / $minimum) / $step)
    $power = [double[]]::new($Grid.Epochs * $count)
    [CambReference]::RegularPower($Model.Data, $power, [ref]$minimum, [ref]$step, [ref]$count, [ref]$Column, [ref]$Column)
    for ($j = 0; $j -lt $Grid.Epochs; ++$j) {
        for ($i = 0; $i -lt $count; ++$i) {
            $reverse = ($Grid.Epochs - $j - 1) * $count + $i
            [pscustomobject]@{
                Epoch = $j
                K     = $minimum * [Math]::Exp($step * $i)
                Power = $power[$reverse]
            }
        }
    }
}

# Check the CLI's non-default transfer_power_var for the same model and
# redshifts used to compute sigma8 and f*sigma8 in CAMB.
function Export-ColdBaryon {
    $model = [CambReference+Model]::new('camb_matter_cb.ini')
    try {
        $model.Calculate($false)
        $grid = [CambReference+MatterGrid]::new($model.Data)
        $redshifts = 2, 0
        if ($grid.Epochs -ne $redshifts.Count) { throw 'Unexpected cold+baryon epochs' }
        $coldBaryon = [int][CambReference+PowerField]::ColdBaryon
        $reducedHubble = .674
        $rows = foreach ($sample in Get-RegularPower $model $grid $coldBaryon) {
            $j = $sample.Epoch
            $sigma = $grid.Sigma[$j]
            $velocity = $grid.Velocity[$j] / $sigma
            $power = $sample.Power / ($reducedHubble * $reducedHubble * $reducedHubble)
            [CambReference]::Row(@($redshifts[$j], $sample.K, $sigma, $velocity, $power))
        }
        Write-Control 'matter_cb' (@('z k_h_mpc_inv gr_sigma gr_fsigma gr_mpc3') + $rows)
    }
    finally { $model.Dispose() }
}

function Export-MatterGrid {
    $model = [CambReference+Model]::new('camb_matter.ini')
    try {
        $model.Calculate($false)
        $grid = [CambReference+MatterGrid]::new($model.Data)
        $redshifts = 10, 4, 2, 1, 0
        if ($grid.Epochs -ne $redshifts.Count -or $grid.TransferEpochs -ne $grid.Epochs) { throw 'Unexpected transfer epochs' }
        $total = $grid.Power('Total', 'Total', $false, $false)
        $cb = $grid.Power('ColdBaryon', 'ColdBaryon', $false, $false)
        $tv = $grid.Power('Total', 'Velocity', $false, $false)
        $raw = [Collections.Generic.List[string]]::new()
        $growth = [Collections.Generic.List[string]]::new()
        $growth.Add('z gr_sigma gr_fsigma')
        $count = $grid.K.Length
        $rows = for ($j = 0; $j -lt $grid.Epochs; ++$j) {
            $sigma = $grid.Sigma[$j]
            $velocity = $grid.Velocity[$j] / $sigma
            $growth.Add([CambReference]::Row(@($redshifts[$j], $sigma, $velocity)))
            for ($i = 0; $i -lt $count; ++$i) {
                $first = ($j * $count + $i) * $grid.Fields
                $reverse = ($grid.Epochs - 1 - $j) * $count + $i
                $transfers = $grid.Transfer[$first..($first + $grid.Fields - 1)]
                $values = @($grid.K[$i], $total[$reverse], $cb[$reverse], $tv[$reverse])
                $raw.Add([CambReference]::Row(@($j) + $values + @(0, $sigma, $velocity) + $transfers))
                [CambReference]::Row(@($redshifts[$j]) + $values + $transfers)
            }
        }
        [IO.File]::WriteAllLines('camb_matter-matter.dat', $raw)
        $header = "z k_mpc_inv gr_linear_mpc3 gr_cb_mpc3 gr_density_velocity_mpc3 $transferFields"
        Write-Control 'matter_grid' (@($header) + $rows)
        Write-Control 'matter_sigma' $growth
        # Total matter, cold+baryon and Weyl, in CAMB's (Mpc/h)^3 units.
        foreach ($column in 7, 8, 10) {
            $regular = foreach ($sample in Get-RegularPower $model $grid $column) {
                [CambReference]::Row(@($sample.Epoch, $sample.K, $sample.Power))
            }
            [IO.File]::WriteAllLines("camb_matter-reg$column.dat", [string[]]$regular)
        }
    }
    finally { $model.Dispose() }
}

# The active mass and sterile effective mass are in eV. CAMB's hierarchy
# indices 1, 2 and 3 denote normal, inverted and degenerate respectively.
function Get-MassModels {
    [ordered]@{
        light    = @(3, 1, .06, 0, 3.046)
        triple   = @(3, 3, .30, 0, 3.046)
        heavy    = @(3, 1, .60, 0, 3.046)
        normal   = @(1, 3, .12, 0, 3.046)
        inverted = @(2, 3, .12, 0, 3.046)
        sterile  = @(1, 3, .12, .30, 3.344)
    }
}

function Export-Matter {
    Export-MatterGrid
    Export-ColdBaryon
    $models = Get-MassModels
    $matter = [Collections.Generic.List[string]]::new()
    $hierarchy = [Collections.Generic.List[string]]::new()
    $growth = [Collections.Generic.List[string]]::new()
    $matter.Add("species sum_mnu_ev z $transferFields p_h")
    $hierarchy.Add("hierarchy meff_sterile_ev neff " + $matter[0])
    $growth.Add('model z gr_sigma gr_fsigma')
    foreach ($name in $models.Keys) {
        $settings = $models[$name]
        $kind, $species, $mass, $sterile, $neff = $settings
        $ordered = $kind -ne 3
        $label = if ($kind -eq 1) { 'normal' } else { 'inverted' }
        $prefix = if ($ordered) { "$label $sterile $neff " } else { '' }
        if ($sterile) { ++$species }
        $model = [CambReference+Model]::new('camb_matter.ini')
        try {
            $model.SetHierarchy($settings[0], $settings[1], $mass, $sterile, $neff)
            $model.Calculate($false)
            $grid = [CambReference+MatterGrid]::new($model.Data)
            $count = $grid.K.Length
            $values = $grid.Power('Total', 'Total', $false, $true)
            foreach ($z in 0, 2) {
                $j = if ($z) { 2 } else { 4 }
                $sigma = $grid.Sigma[$j]
                $growth.Add("$name $z " + [CambReference]::Row(@($sigma, ($grid.Velocity[$j] / $sigma))))
                for ($i = 0; $i -lt $count; ++$i) {
                    $first = ($j * $count + $i) * $grid.Fields
                    $reverse = ($grid.Epochs - 1 - $j) * $count + $i
                    $row = $grid.Transfer[$first..($first + $grid.Fields - 1)] + @($values[$reverse])
                    $line = "$prefix$species $mass $z " + [CambReference]::Row($row)
                    if ($ordered) { $hierarchy.Add($line) } else { $matter.Add($line) }
                }
            }
        }
        finally { $model.Dispose() }
    }
    Write-Control 'matter' $matter
    Write-Control 'hierarchy' $hierarchy
    Write-Control 'matter_growth' $growth

    New-Profile 'matter-mead' @{ do_nonlinear = 1; halofit_version = 9 } 'camb_matter.ini'
    $model = [CambReference+Model]::new('matter-mead.ini')
    try {
        $model.SetHierarchy(3, 1, .06, 0, 3.046)
        $model.Calculate($false)
        $grid = [CambReference+MatterGrid]::new($model.Data)
        $values = $grid.Power('Total', 'Total', $true, $true)
        $count = $grid.K.Length
        $rows = for ($i = 0; $i -lt $count; ++$i) {
            [CambReference]::Row(@($grid.Transfer[$i * $grid.Fields], $values[$i], $values[2 * $count + $i]))
        }
        Write-Control 'matter_mead' (@('k_h_mpc_inv p_h_z0 p_h_z2') + $rows)
    }
    finally { $model.Dispose() }
}

function Export-Hierarchy {
    $models = Get-MassModels
    $bands = [ordered]@{}
    foreach ($name in 'normal', 'inverted', 'sterile') {
        New-LinearProfile $name
        $model = [CambReference+Model]::new("$name.ini")
        try {
            $kind, $species, $mass, $sterile, $neff = $models[$name]
            $model.SetHierarchy($kind, $species, $mass, $sterile, $neff)
            $bands[$name] = Get-Spectrum $model $name $maxCmbEll
        }
        finally { $model.Dispose() }
    }
    Write-Bands 'hierarchy_cls' $bands $maxCmbEll
}

function Export-Line {
    foreach ($item in $tables.Line) {
        $name = "camb_$item"
        $field = Get-IniCount $name 'transfer_power_var'
        if ($field -notin 4, 5, 6) { throw 'Expected a direct 21 cm component.' }
        $model = [CambReference+Model]::new("$name.ini")
        try {
            $model.Calculate($false)
            $grid = [CambReference+MatterGrid]::new($model.Data)
            if ($grid.Epochs -ne $grid.TransferEpochs) { throw "Non-direct 21 cm grid for $name" }
            $power = $grid.Power($field, $field, $false, $false)
            $count = $grid.K.Length
            $lines = for ($j = 0; $j -lt $grid.Epochs; ++$j) {
                $sigma = $grid.Sigma[$j]
                "S $j " + [CambReference]::Row(@($sigma, ($grid.Velocity[$j] / $sigma)))
                for ($i = 0; $i -lt $count; ++$i) {
                    $first = ($j * $count + $i) * $grid.Fields
                    $reverse = ($grid.Epochs - $j - 1) * $count + $i
                    $row = @($grid.K[$i]) + $grid.Transfer[($first + 3)..($first + 5)] + @($power[$reverse])
                    "T $j " + [CambReference]::Row($row)
                }
            }
        }
        finally { $model.Dispose() }
        [CambReference]::Run("$name.ini")
        $angular = for ($j = 0; $j -lt $grid.Epochs; ++$j) {
            $file = "$($name)_sharp_cl_$($j+1).dat"
            foreach ($row in [IO.File]::ReadAllLines($file)) {
                if ($row.StartsWith('#')) { continue }
                $values = $row.Trim() -split '\s+'
                if ($values.Count -ne 4) { throw "Invalid 21 cm angular row in $file" }
                "C $j $($values[0]) $($values[1])"
            }
        }
        if (!$angular) { throw "Missing 21 cm spectra for $name" }
        $columns = '# S epoch sigma8 fsigma8',
        '# T epoch k_Mpc^-1 monopole/k^2 velocity_gradient/k^2 matter_temperature/k^2 selected_power_Mpc^3',
        '# C epoch ell D_ell'
        Write-Control $item ($columns + $lines + $angular)
    }
}

function Set-WindowTables([IntPtr]$Parameters, [int]$Last) {
    foreach ($index in 0, 1) {
        $tracer = if ($index) { 'convergence' } else { 'bias' }
        $rows = [IO.File]::ReadAllLines("camb_windows_$tracer.dat")
        $offset = 0
        if (!$index) {
            $offset = 2
            $dimensions = [int[]]($rows[0] -split '\s+')
            $k = [double[]]($rows[1] -split '\s+')
            $nk = $k.Length
            if ($nk -lt 2 -or $dimensions.Count -ne 2 -or $dimensions[0] -ne $rows.Length - $offset -or
                $dimensions[1] -ne $nk) { throw 'Invalid window bias dimensions' }
        }
        $nz = $rows.Length - $offset
        if ($nz -lt 5) { throw 'Too few selection samples' }
        $z = [double[]]::new($nz)
        $w = [double[]]::new($nz)
        if (!$index) { $bias = [double[]]::new($nz * $nk) }
        for ($i = 0; $i -lt $nz; ++$i) {
            $values = [double[]]($rows[$offset + $i] -split '\s+')
            $z[$i] = $values[0]
            $w[$i] = $values[1]
            if ($i -and $z[$i] -le $z[$i - 1]) { throw 'Expected increasing redshifts' }
            if (!$index) {
                if ($values.Count -ne $nk + 2) { throw 'Incorrect bias row width' }
                for ($j = 0; $j -lt $nk; ++$j) { $bias[$j * $nz + $i] = $values[2 + $j] }
            }
        }
        $window = [CambReference]::ReplaceWindow($Parameters, $Last, $index)
        if ($index) {
            [CambReference]::Table($window, [ref]$nz, $z, $w, [IntPtr]::Zero)
        }
        else {
            [CambReference]::Grid($window, [ref]$nz, [ref]$nk, $z, $k, $w, $bias)
        }
    }
}

function Export-Windows {
    $axes = [Collections.Generic.List[string]]::new()
    $axes.Add('model modes orders time source last')
    foreach ($item in $tables.Windows) {
        if ($item -eq 'sampling_windows') { continue }
        $name = "camb_$item"
        $tabulated = $item -eq 'windows_tabulated'
        if ($tabulated) { New-Profile $name @{} 'camb_windows.ini' }
        if ($item -eq 'windows_21cm_reionization_fractional') {
            # Same full-radiation band in the two output units. Their ratio
            # isolates the signed band mean used to normalize the sources.
            New-Profile $name @{ use_mK = 'F' } 'camb_windows_21cm_reionization.ini'
        }
        $last = Get-IniCount $name 'l_max_scalar'
        $windows = Get-IniCount $name 'num_redshiftwindows'
        $denseBoost = 50
        if ($windows -notin 1, 2 -or $last -lt 2 -or $last -gt 8000 -or
            ($last -lt 50 -and (Get-IniCount $name 'l_sample_boost') -lt $denseBoost)) {
            throw "Unexpected window dimensions for $name"
        }
        $model = [CambReference+Model]::new("$name.ini")
        try {
            if ($tabulated) { Set-WindowTables $model.Parameters $last }
            $null = Get-Spectrum $model $name $last
            $grid = Export-AngularGrid $model $name 0 $windows
            $times = $model.SourceTimes()
            $fields = 3 + $windows
            $matrix = [double[]]::new($fields * $fields * ($last + 1))
            [CambReference]::Covariance($model.Data, [ref]$last, $matrix, [ref]$fields)
        }
        finally { $model.Dispose() }
        $model = [CambReference+Model]::new("$name.ini")
        try {
            if ($tabulated) { Set-WindowTables $model.Parameters $last }
            $source = $model.SourceModes()
        }
        finally { $model.Dispose() }
        $axes.Add("$name " + [CambReference]::Row(@($grid.K.Length, $grid.Ell.Length, $times.Length, $source.Length, $last)))
        $names = @('T', 'E', 'P') + @(1..$windows | ForEach-Object { "W$_" })
        $rows = foreach ($ell in 1..$last) {
            $values = for ($i = 0; $i -lt $fields; ++$i) {
                for ($j = $i; $j -lt $fields; ++$j) {
                    if ($ell -eq 1) { "$($names[$i])x$($names[$j])" }
                    else {
                        $offset = $fields * ($ell * $fields + $j) + $i
                        $value = $matrix[$offset]
                        if ($value -ne $matrix[$fields * ($ell * $fields + $i) + $j]) {
                            throw "Asymmetric window matrix at ell $ell"
                        }
                        $value
                    }
                }
            }
            if ($ell -eq 1) { "ell $($values -join ' ')" } else { "$ell $([CambReference]::Row($values))" }
        }
        Write-Control $item $rows
        if ($tabulated -and (Get-FileHash "$name.dat").Hash -eq (Get-FileHash 'camb_windows.dat').Hash) {
            throw 'The tabulated reference duplicates the Gaussian profile.'
        }
    }
    Write-Control 'sampling_windows' $axes.ToArray()
}

function Export-Spin {
    $tensorLast = 600
    $shortLast = 100
    $bands = [ordered]@{
        tensor = Export-Band 'camb_tensor' $tensorLast -Tensor -Transfer
    }
    # CAMB exposes vector C_l through its file driver. The array interface
    # supplies the independent radial transfers for the same configuration.
    foreach ($case in 'vector', 'magnetic') {
        $name = if ($case -eq 'magnetic') { 'camb_vector_magnetic' } else { 'camb_vector' }
        New-Profile $name @{ output_root = $name } "camb_$case.ini"
        $model = [CambReference+Model]::new("$name.ini")
        try {
            $model.Calculate($false)
            $null = Export-AngularGrid $model $name 1
        }
        finally { $model.Dispose() }
        [CambReference]::Run("$name.ini")
        $file = "$($name)_vecCls.dat"
        if (!(Test-Path -LiteralPath $file)) { $file = "$($name)_vectorCls.dat" }
        $plain = [double[]]::new(4 * ($tensorLast + 1))
        $next = 2
        foreach ($row in [IO.File]::ReadAllLines($file)) {
            if ($row.StartsWith('#')) { continue }
            $values = [double[]]($row.Trim() -split '\s+')
            if ($values.Count -ne 5 -or $values[0] -ne $next) { throw "Invalid vector spectrum in $file" }
            [Array]::Copy($values, 1, $plain, 4 * $next, 4)
            ++$next
        }
        if ($next -ne $tensorLast + 1) { throw "Truncated vector spectrum in $file" }
        $bands[$case] = @{ Plain = $plain }
    }
    Write-Bands 'spin_cls' $bands $tensorLast Spin
    $heavy = Export-Band 'camb_tensor_heavy' $shortLast -Tensor -Transfer
    Write-Bands 'tensor_heavy_cls' @{ 'tensor-heavy' = $heavy } $shortLast Spin
    $curved = [ordered]@{}
    foreach ($case in 'open', 'closed', 'slightclosed') {
        $curved["tensor-$case"] = Export-Band "camb_tensor_$case" $shortLast -Tensor -Transfer
    }
    Write-Bands 'tensor_curved_cls' $curved $shortLast Spin
}

# Read the actual CAMB arrays before disposing the corresponding model.
# The transfer-only, joint CMB-plus-matter and angular grids use different rules.
function Export-TransferSampling {
    $cases = [ordered]@{
        standard   = @{}
        precision  = @{ transfer_high_precision = 'T' }
        entropy    = @{ initial_condition = 2 }
        log        = @{ transfer_high_precision = 'T'; transfer_k_per_logint = 8 }
        open       = @{ omk = .04 }
        closed     = @{ omk = -.04 }
        open_log   = @{ omk = .04; transfer_k_per_logint = 6 }
        closed_log = @{ omk = -.04; transfer_k_per_logint = 6 }
    }
    $axes = [ordered]@{}
    foreach ($case in $cases.Keys) {
        $name = "transfer_grid_$case"
        $settings = @{
            transfer_kmax = 1; transfer_k_per_logint = 0; transfer_high_precision = 'F'
            accuracy_boost = 1; l_accuracy_boost = 1; accurate_massive_neutrino_transfers = 'F'
            transfer_num_redshifts = 1; 'transfer_redshift(1)' = 0
        }
        if ($cases[$case].ContainsKey('omk')) {
            $settings.transfer_kmax = .3
            $settings.transfer_high_precision = 'T'
            $settings.reionization = 'F'
            $settings.accurate_polarization = 'F'
        }
        foreach ($key in $cases[$case].Keys) { $settings[$key] = $cases[$case][$key] }
        New-Profile $name $settings 'camb_matter.ini'
        $model = [CambReference+Model]::new("$name.ini")
        try {
            $model.Calculate($false)
            $axes[$case] = [CambReference+MatterGrid]::new($model.Data).K
        }
        finally { $model.Dispose() }
    }

    # The transfer kmax INI parameter is in h/Mpc. Resolve the 10/Mpc
    # nonlinear tail at the reduced Hubble parameter in camb.ini.
    $reducedHubble = .674
    New-Profile 'transfer_grid_joint' @{
        get_transfer = 'T'; transfer_kmax = (10 / $reducedHubble); transfer_k_per_logint = 0
        transfer_num_redshifts = 1; 'transfer_redshift(1)' = 0; transfer_interp_matterpower = 'F'
        'transfer_filename(1)' = 'tf.dat'; 'transfer_matterpower(1)' = 'pk.dat'; transfer_power_var = 7
    }
    $model = [CambReference+Model]::new('transfer_grid_joint.ini')
    try {
        $axes.source = $model.SourceModes()
        $axes.joint = [CambReference+MatterGrid]::new($model.Data).K
    }
    finally { $model.Dispose() }
    $rows = foreach ($case in $axes.Keys) {
        for ($i = 0; $i -lt $axes[$case].Length; ++$i) {
            "$case " + [CambReference]::Row(@($i, $axes[$case][$i]))
        }
    }
    Write-Control 'sampling_matter' (@('profile index q') + $rows)
}

function Export-AngularSampling {
    $cases = [ordered]@{
        fine     = @{ l_sample_boost = 3 }
        direct   = @{ use_cl_spline_template = 'F' }
        fast     = @{ accurate_reionization = 'F'; accurate_polarization = 'F' }
        mixed    = @{ get_tensor_cls = 'T'; l_max_tensor = 300; k_eta_max_tensor = 500
            initial_ratio = .1; tensor_spectral_index = 0; tensor_nrun = 0 
        }
        damping  = @{ l_max_scalar = 5500; k_eta_max_scalar = 13500 }
        extended = @{ l_max_scalar = 8000; k_eta_max_scalar = 20000 }
    }
    $rows = foreach ($case in $cases.Keys) {
        $name = "angular_grid_$case"
        $settings = @{
            accuracy_boost = 1; l_accuracy_boost = 1; l_sample_boost = 1
            l_max_scalar = 300; k_eta_max_scalar = 800
        }
        foreach ($key in $cases[$case].Keys) { $settings[$key] = $cases[$case][$key] }
        New-LinearProfile $name $settings
        $model = [CambReference+Model]::new("$name.ini")
        try {
            $model.Calculate($false)
            $grid = [CambReference+AngularGrid]::new($model.Data, 0, 0)
            $band = [CambReference+Spectra]::new($model.Data, $settings.l_max_scalar, $false, $false)
            for ($i = 0; $i -lt $grid.Ell.Length; ++$i) {
                "$case " + [CambReference]::Row(@($i, $grid.Ell[$i], $grid.K.Length, $band.LensedLimit))
            }
        }
        finally { $model.Dispose() }
    }
    Write-Control 'sampling_angular' (@('profile index ell modes lensed_max') + $rows)
}

function Export-Sampling {
    $sourceLast = 300
    New-LinearProfile 'sampling' @{
        l_max_scalar = $sourceLast; k_eta_max_scalar = 800; accuracy_boost = 1; l_accuracy_boost = 1; l_sample_boost = 1
    }
    $model = [CambReference+Model]::new('sampling.ini')
    try {
        $band = Get-Spectrum $model 'sampling' $sourceLast
        $grid = Export-AngularGrid $model 'sampling'
        $axes = [ordered]@{ modes = $grid.K; weights = $model.ModeWeights(); time = $model.SourceTimes() }
    }
    finally { $model.Dispose() }
    if ($axes.weights.Length -ne $axes.modes.Length) { throw 'Inconsistent CAMB integration grid' }
    $model = [CambReference+Model]::new('sampling.ini')
    try { $axes.source = $model.SourceModes() } finally { $model.Dispose() }
    $samples = foreach ($key in $axes.Keys) {
        for ($i = 0; $i -lt $axes[$key].Length; ++$i) {
            "$key " + [CambReference]::Row(@($i, $axes[$key][$i]))
        }
    }
    Write-Control 'sampling_axes' (@('axis index value') + $samples)
    if ($grid.Sources -ne 3) { throw 'Expected temperature, polarization and lensing transfers' }
    $peaks = for ($j = 0; $j -lt $grid.Ell.Length; ++$j) {
        $values = for ($s = 0; $s -lt $grid.Sources; ++$s) {
            $i = $grid.Peak($j, $s)
            $grid.K[$i]
            $grid.Values[($i * $grid.Ell.Length + $j) * $grid.Sources + $s]
        }
        "$($grid.Ell[$j]) $([CambReference]::Row($values))"
    }
    # The sampling API compares the dimensionless transfer integral itself.
    $temperature = 2.7255e6
    $squared = $temperature * $temperature
    $orders = 2, 3, 7, 10, 14, 16, 30, 39, 41, 67, 90, 107, 115, 130, 140, 148, 150
    if ($band.LensedLimit -lt $orders[-1]) { throw 'The lensed sampling control is incomplete.' }
    $rows = foreach ($ell in $orders) {
        $s = 4 * $ell
        $p = 3 * $ell
        $row = ($band.Plain[$s] / $squared), ($band.Plain[$s + 1] / $squared), ($band.Plain[$s + 3] / $squared),
        $band.Lens[$p], ($band.Lens[$p + 1] / $temperature), ($band.Lens[$p + 2] / $temperature),
        ($band.Lensed[$s] / $squared), ($band.Lensed[$s + 1] / $squared), ($band.Lensed[$s + 2] / $squared), ($band.Lensed[$s + 3] / $squared)
        "$ell $([CambReference]::Row($row))"
    }
    $header = 'ell TT EE TE PP PT PE lensed_TT lensed_EE lensed_BB lensed_TE'
    Write-Control 'sampling' (@('ell k_T T k_E E k_phi phi') + $peaks + @($header) + $rows)
}

function Export-Remapping {
    $gradientLast = 550
    $lensedLast = 150
    foreach ($last in 320, 800) {
        $extended = $last -eq 320
        $name = if ($extended) { 'remap' } else { 'remap800' }
        $boost = if ($extended) { 4 } else { 1 }
        $sample = if ($extended) { 2 } else { 1 }
        $phase = if ($extended) { 3000 } else { 3500 }
        $accurate = if ($extended) { 'T' } else { 'F' }
        New-LinearProfile $name @{
            l_max_scalar = $last; k_eta_max_scalar = $phase; accuracy_boost = $boost; l_accuracy_boost = $boost
            l_sample_boost = $sample; accurate_BB = $accurate
        }
        $band = Export-Band $name $last -Gradients:(!$extended)
        if ($band.LensedLimit -lt $lensedLast) { throw "Short remapping control for $name" }
        $rows = for ($ell = 2; $ell -le $last; ++$ell) {
            $s = 4 * $ell
            $values = $band.Plain[$s, ($s + 1), ($s + 3)] + @($band.Lens[3 * $ell])
            if ($ell -le $lensedLast) { $values += $band.Lensed[$s..($s + 3)] }
            "$ell $([CambReference]::Row($values))"
        }
        $header = "# CAMB linear l_max_scalar=$last k_eta_max_scalar=$phase boosts=$boost accurate_BB=$accurate",
        "# ell TT EE TE PP followed through ell=$lensedLast by lensed TT EE BB TE, all in D_ell conventions"
        Write-Control $name ($header + $rows)
        if (!$extended) {
            $rows = for ($ell = 2; $ell -le $gradientLast; ++$ell) {
                $start = 8 * $ell
                "$ell $([CambReference]::Row($band.Gradients[$start..($start+7)]))"
            }
            $header = 'ell t_grad_t e_grad_e b_grad_b pp_perp t_grad_e tp_perp grad_t_squared grad_t_grad_t'
            Write-Control 'gradient800' (@($header) + $rows)
        }
    }
}

function Export-Scalar {
    Export-Sampling
    Export-TransferSampling
    Export-AngularSampling
    Export-Remapping
    New-LinearProfile 'linear'
    New-Profile 'mead' @{ do_nonlinear = 2 }
    $bands = [ordered]@{}
    foreach ($name in 'linear', 'mead') { $bands[$name] = Export-Band $name $maxCmbEll }
    Write-Bands 'camb' $bands $maxCmbEll
    Write-Bands 'unlensed' @{ unlensed = $bands.linear } $maxCmbEll Primary
}

function Export-Geometry {
    $primaryLast = 300
    $primary = [ordered]@{}
    foreach ($case in 'flat', 'open', 'closed') {
        $primary["scalar-primary-$case"] = Export-Band "camb_scalar_primary_$case" $primaryLast -Transfer
    }
    Write-Bands 'scalar_primary_cls' $primary $primaryLast Primary
    foreach ($item in $tables.Geometry) {
        if ($item -eq 'scalar_primary_cls') { continue }
        $key = $item -replace '_cls$', ''
        $name = "camb_$key"
        $label = $key.Replace('_', '-')
        $last = Get-IniCount $name 'l_max_scalar'
        $band = Export-Band $name $last -Transfer
        $limit = if ($key -match 'flatsky|harmonic') { 550 } else { $band.LensedLimit }
        if ($limit -lt 2) { throw "No lensed spectra for $label" }
        Write-Bands $item @{ $label = $band } $limit
    }
}

function Get-ModeHistory($Model, [string]$Name) {
    $times = [double[]]@(300, 3000, 9000, 11750, 12800)
    $k = [double[]]@(.0003, .002, .025)
    $values = [CambReference]::Evolution($Model.Data, $k, $times)
    $width = [CambReference]::EvolutionWidth
    $columns = [CambReference]::EvolutionColumns
    for ($i = 0; $i -lt $k.Length; ++$i) {
        for ($j = 0; $j -lt $times.Length; ++$j) {
            $start = ($i * $times.Length + $j) * $width
            $row = foreach ($column in $columns) { $values[$start + $column] }
            "$Name " + [CambReference]::Row(@($k[$i], $times[$j]) + $row)
        }
    }
}

function Export-DarkEnergy {
    $models = [ordered]@{
        cold  = @{ dark_energy_model = 'fluid'; w = -.8; wa = .15; cs2_lam = 0 }
        sound = @{ dark_energy_model = 'fluid'; w = -.8; wa = .15; cs2_lam = .08 }
        ppf   = @{ dark_energy_model = 'ppf'; w = -.8; wa = .15; cs2_lam = 1 }
        table = @{ dark_energy_model = 'fluid'; use_tabulated_w = 'T'; wafile = 'camb_dark_energy_fluid.dat'; cs2_lam = .08 }
        cross = @{ dark_energy_model = 'ppf'; use_tabulated_w = 'T'; wafile = 'camb_dark_energy_crossing.dat'; cs2_lam = 1 }
        axion = @{ dark_energy_model = 'AxionEffectiveFluid'; AxionEffectiveFluid_w_n = .5
            AxionEffectiveFluid_zc = 3000; AxionEffectiveFluid_fde_zc = .05; AxionEffectiveFluid_theta_i = 2.5 
        }
    }
    $bands = [ordered]@{}
    $rows = foreach ($key in $models.Keys) {
        $name = "de-$key"
        New-LinearProfile $name $models[$key]
        $model = [CambReference+Model]::new("$name.ini")
        try {
            $model.Calculate($true)
            Get-ModeHistory $model $key
        }
        finally { $model.Dispose() }
        $bands[$name] = Export-Band $name $maxCmbEll
    }
    Write-Control 'dark_energy' (@($evolutionHeader) + $rows)
    Write-Bands 'dark_energy_cls' $bands $maxCmbEll
}

function Export-Quintessence {
    # Give CAMB physical inputs through its INI reader. Only the resolved
    # parameters and the adaptive background knots require native descriptors.
    $models = [ordered]@{
        qfit  = @('quint-3500', 3, 2.8, .05, 5e-54, 3500, .08)
        qfit2 = @('quint-3000', 3, 3.1, .05, 5e-54, 3000, .05)
        q2    = @('', 2, 2.6, .11, 2.5e-54, 0, 0)
        q3    = @('quint-n3', 3, 3.1, .05, 5e-54, 0, 0)
        q4    = @('quint-n4', 4, 2.8, .08, 1.5e-54, 0, 0)
        qhalf = @('quint-n2.5', 2.5, 2.8, .08, 2.5e-54, 0, 0)
    }
    $knots = 20
    $bands = [ordered]@{}
    $history = [Collections.Generic.List[string]]::new()
    $history.Add('model n f m theta_i zc fde_zc log_count substeps')
    $rows = foreach ($key in $models.Keys) {
        $label, $n, $angle, $f, $mass, $redshift, $fraction = $models[$key]
        $name = "q-$key"
        $matchPeak = if ($redshift) { 'T' } else { 'F' }
        $lensing = if ($label) { 'T' } else { 'F' }
        New-LinearProfile $name @{
            dark_energy_model = 'EarlyQuintessence'; do_lensing = $lensing
            EarlyQuintessence_n = $n; EarlyQuintessence_theta_i = $angle; EarlyQuintessence_f = $f
            EarlyQuintessence_m = $mass; EarlyQuintessence_zc = $redshift; EarlyQuintessence_fde_zc = $fraction
            EarlyQuintessence_use_zc = $matchPeak
        }
        $model = [CambReference+Model]::new("$name.ini")
        try {
            $model.Calculate($true)
            $field = [CambReference]::Field($model.Data)
            if ($field.n -ne $n -or $field.theta -ne $angle -or $field.use_zc -ne [int][bool]$redshift) {
                throw "CAMB did not read the field settings in $name.ini"
            }
            $a = [CambReference]::CopyValues($field.a)
            $phi = [CambReference]::CopyValues($field.phi)
            $velocity = [CambReference]::CopyValues($field.phidot)
            $density = [CambReference]::CopyValues($field.fde)
            if ($a.Length -lt $field.npoints -or $a.Length -ne $phi.Length -or
                $a.Length -ne $velocity.Length -or $a.Length -ne $density.Length) {
                throw "Inconsistent field table for $key"
            }
            $summary = $field.n, $field.f, $field.m, $field.theta, $field.zc, $field.fde_zc, $field.npoints, ($a.Length - $field.npoints)
            $history.Add("$key " + [CambReference]::Row($summary))
            $samples = for ($i = 0; $i -lt $a.Length; ++$i) {
                [CambReference]::Row(@($a[$i], $phi[$i], $velocity[$i], $density[$i]))
            }
            [IO.File]::WriteAllLines("$name-bg.dat", [string[]]$samples)
            for ($i = 0; $i -lt $knots; ++$i) {
                $j = [int][Math]::Round(($a.Length - 1) * $i / ($knots - 1))
                $history.Add([CambReference]::Row(@($a[$j], $phi[$j], $velocity[$j])))
            }
            Get-ModeHistory $model $key
        }
        finally { $model.Dispose() }
        $band = Export-Band $name $maxCmbEll
        if ($label) { $bands[$label] = $band }
    }
    Write-Control 'quintessence' (@($evolutionHeader) + $rows)
    Write-Control 'quintessence_background' $history
    Write-Bands 'quintessence_cls' $bands $maxCmbEll
}

function Export-Bispectrum {
    $lensingLast = 50
    $localLast = 12
    foreach ($name in 'bispectrum', 'local') {
        $local = $name -eq 'local'
        $settings = @{ output_root = $name; bispectrum_full_output_file = 'bis'; bispectrum_full_output_sparse = 'F' }
        if ($local) { $settings.bispectrum_export_alpha_beta = 'T' }
        New-Profile $name $settings "camb_$name.ini"
        $last = if ($local) { $localLast } else { $lensingLast }
        $kind = if ($local) { 'Primary' } else { 'Lensed' }
        $band = Export-Band $name $last -Transfer
        Write-Bands "$($name)_cls" @{ $name = $band } $last $kind
        [CambReference]::Run("$name.ini")
    }

    $header = '# CAMB GetBispectrum, microkelvin cubed. All base-2 slices and selected full-table triangles.',
    '# Even L1 L2 L3 TTT TTE TET TEE ETT ETE EET EEE',
    '# Odd L1 L2 L3 TTB TEB TBT TBE ETB EEB EBT EBE BTT BTE BET BEE'
    $slices = foreach ($delta in 0, 1, 2) {
        , ([IO.File]::ReadAllLines("bispectrum_bispectrum_lensing_base_2_delta_$delta.dat"))
    }
    $rows = foreach ($l2 in 2..$lensingLast) {
        foreach ($delta in 0, 1, 2) {
            $l3 = $l2 + $delta
            if ($l3 -gt $lensingLast) { continue }
            $data = $slices[$delta][$l2 - 2].Trim() -split '\s+'
            $width = if ($delta -eq 1) { 13 } else { 9 }
            if ($data.Count -ne $width -or [int]$data[0] -ne $l2) { throw "Invalid base-2 slice at $l2,$l3" }
            "2 $l2 $l3 " + ($data[1..($width - 1)] -join ' ')
        }
    }
    $sample = '3 8 11', '4 5 7', '5 7 8', '7 9 12', '10 13 13', '14 28 30', '19 24 35',
    '30 40 42', '31 32 33', '36 38 48', '40 40 40', '41 41 42', '48 48 48', '50 50 50'
    $selected = foreach ($line in [IO.File]::ReadLines('bispectrum_bis_lensing.dat')) {
        $values = $line.Trim() -split '\s+'
        if ([int]$values[0] -gt $lensingLast) { break }
        if (($values[0..2] -join ' ') -in $sample) { $values -join ' ' }
    }
    if ($selected.Count -ne $sample.Count) { throw 'Incomplete lensing bispectrum' }
    Write-Control 'bispectrum' ($header + $rows + $selected)

    $localRows = foreach ($line in [IO.File]::ReadLines('local_bis_fnl.dat')) {
        $values = $line.Trim() -split '\s+'
        if ($values.Count -ne 11) { throw 'Invalid local bispectrum row' }
        $values -join ' '
    }
    $header = '# CAMB GetBispectrum, unit local f_NL, microkelvin cubed', '# L1 L2 L3 TTT TTE TET TEE ETT ETE EET EEE'
    Write-Control 'local' ($header + $localRows)
    $radii = [IO.File]::ReadAllLines('local__alpha_beta_r.txt')
    $alpha = [IO.File]::ReadAllLines('local__alpha.txt')
    $beta = [IO.File]::ReadAllLines('local__beta.txt')
    if ($radii.Count -ne $alpha.Count -or $radii.Count -ne $beta.Count) { throw 'Inconsistent radial grid' }
    $shells = 41
    $radial = for ($sample = 0; $sample -lt $shells; ++$sample) {
        $i = [int][Math]::Round(($radii.Length - 1) * $sample / ($shells - 1))
        $values = ($radii[$i].Trim(), $alpha[$i].Trim(), $beta[$i].Trim() -join ' ') -split '\s+'
        if ($values.Count -ne 1 + 2 * ($localLast - 1)) { throw "Incomplete shell $i" }
        "$i " + ($values -join ' ')
    }
    $header = '# CAMB GetRadialFunctions, selected rows from alpha, beta, alpha_beta_r',
    '# Zero-based shell index, radius in Mpc, temperature alpha(2:12), beta(2:12) with InternalScale'
    Write-Control 'local_radial' ($header + $radial)
}

# Leave INI definitions intact. Replace only generated tables, after all
# workers have completed. Sibling staging also works with a relocated obj.
function Publish-CambControls([string[]]$Files) {
    $id = [Guid]::NewGuid().ToString('N')
    $changed = [Collections.Generic.List[string]]::new()
    $previous = [Collections.Generic.List[string]]::new()
    $obsolete = Get-ChildItem -LiteralPath $reference -File -Filter 'camb*.dat' |
    Where-Object { $_.Name -notin $Files -and $_.Name -notin $inputTables }
    try {
        foreach ($file in $Files) {
            $target = Join-Path $reference $file
            $new = Join-Path $exports $file
            if (Test-Path -LiteralPath $target) {
                if ((Get-FileHash -LiteralPath $target).Hash -eq (Get-FileHash -LiteralPath $new).Hash) { continue }
                $previous.Add($target)
            }
            $pending = "$target.$id.pending"
            try {
                [IO.File]::Copy($new, $pending)
                if (Test-Path -LiteralPath $target) { [IO.File]::Replace($pending, $target, "$target.$id.previous") }
                else { [IO.File]::Move($pending, $target) }
                $changed.Add($target)
            }
            finally {
                if (Test-Path -LiteralPath $pending) { Remove-Item -LiteralPath $pending -Force }
            }
        }
        foreach ($item in $obsolete) {
            [IO.File]::Move($item.FullName, "$($item.FullName).$id.previous")
            $previous.Add($item.FullName)
        }
    }
    catch {
        foreach ($target in $changed) {
            if ($target -notin $previous) { Remove-Item -LiteralPath $target -Force }
        }
        foreach ($target in $previous) {
            $backup = "$target.$id.previous"
            if (Test-Path -LiteralPath $backup) { [IO.File]::Move($backup, $target, $true) }
        }
        throw
    }
    foreach ($target in $previous) { Remove-Item -LiteralPath "$target.$id.previous" -Force }
}

# A worker has its own CAMB global state, current directory and OpenMP pool.
# Only the parent publishes. A completion marker catches Fortran STOP even
# when the native process exits successfully without finishing its tables.
$exports = Join-Path $Workspace 'exports'
if ($Profile) {
    if (!$tables.Contains($Profile)) { throw "Unknown CAMB export group $Profile" }
    Set-Location -LiteralPath $exports
    [Environment]::CurrentDirectory = $exports
    [Globalization.CultureInfo]::CurrentCulture = $culture
    Add-Type -Path (Join-Path $PSScriptRoot 'CambReference.cs')
    [CambReference]::Load($library, $metadata)
    & "Export-$Profile"
    [IO.File]::WriteAllText("$Profile.complete", $metadata.sha256)
    return
}

if ($metadata.camb -notmatch '^[a-f0-9]{40}$' -or $metadata.forutils -notmatch '^[a-f0-9]{40}$') {
    throw 'Missing master revision in the CAMB build record.'
}
if (Test-Path -LiteralPath $exports) { throw 'CAMB exports require a clean workspace.' }
$null = [IO.Directory]::CreateDirectory($exports)
foreach ($ini in Get-ChildItem -LiteralPath $reference -File -Filter '*.ini') {
    Copy-Item -LiteralPath $ini.FullName -Destination $exports
}
foreach ($inputFile in $inputTables) {
    Copy-Item -LiteralPath (Join-Path $reference $inputFile) -Destination $exports
}
Copy-Item -LiteralPath (Join-Path $runtime $template) -Destination $exports
Copy-Item -LiteralPath $record -Destination $exports

# The Windows C runtime can cache its environment before the worker script
# starts. Pass a serial OpenMP configuration at process creation.
function Invoke-CambWorker([string]$Group) {
    $start = [Diagnostics.ProcessStartInfo]::new((Get-Process -Id $PID).Path)
    $start.UseShellExecute = $false
    $start.CreateNoWindow = $true
    $start.WorkingDirectory = $exports
    $start.Environment['OMP_NUM_THREADS'] = '1'
    $start.Environment['OMP_THREAD_LIMIT'] = '1'
    $start.Environment['OMP_MAX_ACTIVE_LEVELS'] = '1'
    $start.Environment['OMP_WAIT_POLICY'] = 'PASSIVE'
    foreach ($arg in '-NoProfile', '-File', $PSCommandPath, '-Workspace', $Workspace, '-Profile', $Group) {
        $start.ArgumentList.Add($arg)
    }
    $worker = [Diagnostics.Process]::Start($start)
    try {
        $worker.WaitForExit()
        if ($worker.ExitCode) { throw "CAMB group $Group failed with exit code $($worker.ExitCode)" }
    }
    finally { $worker.Dispose() }
}

$controls = [Collections.Generic.List[string]]::new()
foreach ($group in $tables.Keys) {
    Write-Host "Exporting CAMB $($metadata.version) $group"
    Invoke-CambWorker $group
    $complete = Join-Path $exports "$group.complete"
    if (!(Test-Path -LiteralPath $complete) -or
        [IO.File]::ReadAllText($complete) -ne $metadata.sha256) { throw "Incomplete CAMB profile $group" }
    Remove-Item -LiteralPath $complete
    foreach ($name in $tables[$group]) {
        $file = Get-TableName $name
        $path = Join-Path $exports $file
        if ($file -in $inputTables -or $file -in $controls -or !(Test-Path -LiteralPath $path -PathType Leaf) -or
            (Select-String -LiteralPath $path -Pattern '(?i)(^|\s)[+-]?(?:NaN|Inf(?:inity)?|\*+)(\s|$)' -Quiet)) {
            throw "Invalid CAMB export $file"
        }
        $controls.Add($file)
    }
}
$version = [ordered]@{
    version         = $metadata.version
    camb            = $metadata.camb
    forutils        = $metadata.forutils
    transfer_fields = $metadata.transfer_fields
}
[IO.File]::WriteAllText((Join-Path $exports 'camb_version.json'), (($version | ConvertTo-Json) -replace "`r", '') + "`n")
$controls.Add('camb_version.json')
Publish-CambControls $controls
Write-Host "Verified $($controls.Count - 1) CAMB tables in $reference"
