#Requires -Version 7.0
# CAMB 1.6.6 chooses its last lensed multipole on the sampled angular grid.
# Each set shares a source limit but has different output lengths.
function Get-CambScalarGrid([string]$Reference) {
    $grid = switch ($Reference) {
        'scalar-open' { @{ OmK=0.05; Last=183; Modes=707; Sources=101; Orders=43 } }
        'scalar-closed' { @{ OmK=-0.05; Last=190; Modes=1665; Sources=69; Orders=44 } }
        'scalar-slightclosed' { @{ OmK=-0.01; Last=200; Modes=774; Sources=75; Orders=44 } }
        'scalar-open-wide' { @{ OmK=0.05; Last=1074; Modes=1806; Sources=166; Orders=60; Epochs=667 } }
        'scalar-closed-wide' { @{ OmK=-0.05; Last=1064; Modes=6664; Sources=144; Orders=63; Epochs=696 } }
        'scalar-slightclosed-wide' { @{ OmK=-0.01; Last=1082; Modes=1710; Sources=146; Orders=62; Epochs=684 } }
        default { throw "Unknown curved scalar profile $Reference" }
    }
    if ($Reference -like '*-wide') {
        $grid.SourceLimit = 1200
        $grid.Phase = 4800
    } else {
        $grid.SourceLimit = 300
        $grid.Phase = 1200
        $grid.Epochs = 557
    }
    return $grid
}

# Load CAMB text columns as raw C_ell. All arrays start at $First.
function Get-CambReference {
    param([string]$Reference, [string[]]$Channels, [int]$First, [int]$Last)
    $size = $Last - $First + 1
    $columns = @{ tt='tt'; ee='ee'; bb='bb'; te='te'; phi_phi='pp'; phi_t='tp'; phi_e='ep' }
    $ref = @{}
    $table = switch ($Reference) {
        'unlensed' { 'camb166_unlensed.dat' }
        { $_ -like 'scalar-*' } { "camb166_$($Reference.Replace('-', '_'))_cls.dat" }
        'tensor-heavy' { 'camb166_tensor_heavy_cls.dat' }
        { $_ -in 'tensor-open','tensor-closed','tensor-slightclosed' } { 'camb166_tensor_curved_cls.dat' }
        { $_ -in 'tensor','vector','magnetic' } { 'camb166_spin_cls.dat' }
        { $_ -like 'de-*' } { 'camb166_dark_energy_cls.dat' }
        { $_ -like 'quint-*' } { 'camb166_quintessence_cls.dat' }
        { $_ -in 'normal','inverted','sterile' } { 'camb166_hierarchy_cls.dat' }
        default { 'camb166.dat' }
    }
    $data = [IO.File]::ReadAllLines((Join-Path $PSScriptRoot "reference/$table"))
    if ($Last -ge $data.Count + 1) { throw "Reference $Reference stops at ell=$($data.Count)" }
    $header = $data[0].Split(' ')
    foreach ($key in $channels) {
        $col = [Array]::IndexOf($header, "${Reference}_$($columns[$key])")
        if ($col -lt 0) { throw "Missing $key in the pinned CAMB table" }
        $values = [double[]]::new($size)
        for ($i = 0; $i -lt $size; ++$i) {
            $ell = $i + $First
            $fields = $data[$ell-1].Split(' ')
            if ([int]$fields[0] -ne $ell -or $fields.Count -ne $header.Count) { throw "Invalid reference at ell=$ell" }
            $value = [double]$fields[$col]
            if ($Reference -ne 'saved') {
                # Convert CAMB's text conventions to raw C_l. Potential modes
                # carry one extra sqrt(l(l+1)) per phi field.
                $ll = $ell * ($ell + 1.)
                $value *= 2 * [Math]::PI / $ll
                if ($key -eq 'phi_phi') { $value /= $ll }
                if ($key -in 'phi_t','phi_e') { $value /= [Math]::Sqrt($ll) }
            }
            if (![double]::IsFinite($value)) { throw "Nonfinite $key reference at ell=$ell" }
            $values[$i] = $value
        }
        $ref[$key] = $values
    }
    return $ref
}

# Use Flow's JSONL interface to score the independent CAMB spectra
# with the same nuisance defaults, calibration and products as the solver.
function Get-CambReferenceScore {
    param([string]$Flow, [string]$Reference, [string]$Output,
          [string[]]$Likelihood, [int]$MaxEll)
    $first = 2
    $keys = 'tt','ee','bb','te','phi_phi'
    $raw = Get-CambReference $Reference $keys $first $MaxEll
    $path = Join-Path $Output "reference-$Reference.jsonl"
    $writer = [IO.StreamWriter]::new($path)
    try {
        $format = '{{"event":"cmb_point","solution":"{0}","ell":{1},"tt":{2:R},"ee":{3:R},"bb":{4:R},"te":{5:R},"phi_phi":{6:R}}}'
        for ($ell = $first; $ell -le $MaxEll; ++$ell) {
            $i = $ell - $first
            foreach ($solution in 'lqc','gr') {
                $values = $solution,$ell,$raw.tt[$i],$raw.ee[$i],$raw.bb[$i],$raw.te[$i],$raw.phi_phi[$i]
                $writer.WriteLine([string]::Format([Globalization.CultureInfo]::InvariantCulture,$format,$values))
            }
        }
    } finally { $writer.Dispose() }
    $json = & $Flow cmb --score-spectra $path @Likelihood
    if ($LASTEXITCODE) { throw "PR3 failed on the $Reference reference" }
    $score = ($json | ConvertFrom-Json).log_likelihood
    if ($null -eq $score.gr.total -or ![double]::IsFinite($score.gr.total) -or
        $score.gr.total -ne $score.lqc.total) { throw "Invalid reference score for $path" }
    return $score.gr
}
