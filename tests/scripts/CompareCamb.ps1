# Compare one or more successive Flow JSONL runs with fixed CAMB data.
param(
    [Parameter(Mandatory)][string[]]$Path,
    [ValidateSet('linear','mead','normal','inverted','sterile','unlensed',
                 'de-cold','de-sound','de-ppf','de-table','de-cross','de-axion',
                 'quint-3500','quint-3000','quint-n3','quint-n4','quint-n2.5',
                 'scalar-flatsky','scalar-flatsky-bb','scalar-harmonic','bispectrum','local',
                 'scalar-primary-flat','scalar-primary-open','scalar-primary-closed',
                 'scalar-open','scalar-closed','scalar-slightclosed',
                 'scalar-open-wide','scalar-closed-wide','scalar-slightclosed-wide',
                 'tensor','tensor-heavy','tensor-open','tensor-closed','tensor-slightclosed','vector','magnetic')][string]$Reference = 'linear',
    [ValidateRange(2,2508)][int]$First = 30,
    [ValidateRange(2,2508)][int]$Last = 2508,
    [ValidateSet('gr','lqc')][string]$Solution = 'gr',
    [switch]$Cross,
    [switch]$Gradients
)
Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
. (Join-Path $PSScriptRoot 'CambReference.ps1')
$spin = $Reference -in 'tensor','tensor-heavy','tensor-open','tensor-closed','tensor-slightclosed','vector','magnetic'
$scalarProfile = $Reference -like 'scalar-*' -or $Reference -in 'bispectrum','local'
$primaryOnly = $Reference -eq 'local' -or $Reference -like 'scalar-primary-*'
if ($scalarProfile) { $profileGrid = Get-CambScalarGrid $Reference }
if ($spin -or $scalarProfile) {
    if (!$PSBoundParameters.ContainsKey('First')) { $First = 2 }
    if (!$PSBoundParameters.ContainsKey('Last')) {
        $Last = if ($scalarProfile) { $profileGrid.Last }
                elseif ($Reference -like 'tensor-*') { 100 }
                else { 600 }
    }
}
$event = switch ($Reference) {
    { $_ -like 'tensor*' } { 'cmb_tensors' }
    { $_ -in 'vector','magnetic' } { 'cmb_vectors' }
    default { 'cmb_c_scalar' }
}
if ($First -gt $Last) { throw 'Empty multipole range' }
if ($Cross -and ($spin -or $primaryOnly -or $Reference -eq 'unlensed')) { throw 'This reference lacks lensing cross spectra' }
$size = $Last - $First + 1
$primary = if ($primaryOnly -or $Reference -eq 'unlensed') {
    'tt','ee','te'
} elseif ($spin) {
    'tt','ee','bb','te'
} else {
    'tt','ee','bb','te','phi_phi'
}
$crossKeys = 'phi_t','phi_e'
$channels = $primary
if ($Cross) { $channels += $crossKeys }
$scaleBy = @{ te=@('tt','ee'); phi_t=@('phi_phi','tt'); phi_e=@('phi_phi','ee') }
$ref = Get-CambReference $Reference $channels $First $Last
if ($Gradients) {
    if (!(Test-CambGradientProfile $Reference)) { throw "No gradient fixture for $Reference" }
    $gradientRef = Get-CambGradientReference $First $Last
    $gradientKeys = @($gradientRef.Keys)
    $channels += $gradientKeys
    foreach ($key in $gradientKeys) { $ref[$key] = $gradientRef[$key] }
    # Normalize signed polarization responses by E, and mixed responses
    # by the geometric mean of the T and E spectra.
    foreach ($key in 'b_grad_b','pp_perp') { $scaleBy[$key] = 'e_grad_e','e_grad_e' }
    foreach ($key in 't_grad_e','tp_perp') { $scaleBy[$key] = 't_grad_t','e_grad_e' }
    foreach ($key in 'grad_t_squared','grad_t_grad_t') { $scaleBy[$key] = 't_grad_t','t_grad_t' }
}
$before = $null

function Get-Median([double[]]$Values) {
    [Array]::Sort($Values)
    $mid = $Values.Length -shr 1
    if ($Values.Length % 2) { return $Values[$mid] }
    return ($Values[$mid-1] + $Values[$mid]) / 2
}

$percentile95 = [int][Math]::Ceiling(.95 * $size) - 1
foreach ($item in $Path) {
    $rows = @{}
    foreach ($key in $channels) { $rows[$key] = [double[]]::new($size) }
    $count = 0
    $crossCount = 0
    $gradientCount = 0
    $meta = $null
    foreach ($line in [IO.File]::ReadLines((Resolve-Path -LiteralPath $item).Path)) {
        if ($line.StartsWith('{"event":"cmb_bispectrum')) { continue }
        $point = ConvertFrom-Json -InputObject $line
        if (!$point.PSObject.Properties['event']) { continue }
        if ($point.event -eq $event) {
            if ($null -ne $meta -or $point.primordial_model -ne 'power-law') { throw "Expected one power-law run in $item" }
            if ($Reference -eq 'unlensed' -and $point.alens -ne 0.) { throw "Expected --alens 0 for $item" }
            if ($primaryOnly -and (!$point.primary_only -or $point.alens -ne 0. -or $point.limber_phi_lmin)) {
                throw "Expected primary-only sources in $item"
            }
            $meta = $point
            continue
        }
        if ($point.event -ne 'cmb_point' -and !($Cross -and $point.event -eq 'cmb_lens_cross') -and
            !($Gradients -and $point.event -eq 'cmb_lens_gradient')) { continue }
        if ($point.ell -lt $First -or $point.ell -gt $Last) { continue }
        if ($point.event -eq 'cmb_lens_cross') {
            $pos = $crossCount++
            $fields = $crossKeys
            $prefix = "${Solution}_"
        } elseif ($point.event -eq 'cmb_lens_gradient') {
            if ($point.solution -ne $Solution) { continue }
            $pos = $gradientCount++
            $fields = $gradientKeys
            $prefix = ''
        } else {
            if ($point.solution -ne $Solution) { continue }
            if ($primaryOnly -and ($point.bb -ne 0. -or $point.phi_phi -ne 0.)) {
                throw "Unexpected lensing signal at ell $($point.ell) in $item"
            }
            $pos = $count++
            $fields = $primary
            $prefix = ''
        }
        if ($point.ell -ne ($First + $pos)) { throw "Unexpected multipole in $item" }
        foreach ($key in $fields) {
            $value = $point."$prefix$key"
            if ($null -eq $value -or ![double]::IsFinite($value)) { throw "Invalid $key in $item" }
            $rows[$key][$pos] = $value
        }
    }
    if ($null -eq $meta -or $count -ne $size -or ($Cross -and $crossCount -ne $size) -or
        ($Gradients -and ($gradientCount -ne $size -or $meta.gradient_rows -ne 2*($meta.lmax-1)))) {
        throw "Incomplete $event run in $item"
    }
    foreach ($key in $channels) {
        $errors = [double[]]::new($size)
        $changes = [double[]]::new($size)
        for ($i = 0; $i -lt $size; ++$i) {
            # At zero crossings normalize a signed cross spectrum by the
            # geometric mean of the corresponding reference auto spectra.
            $scale = $ref[$key][$i]
            # Truncating the remapping sum at ell=300 gives signed BB in
            # CAMB. Keep its sign in the residual and use its magnitude here.
            if ($scalarProfile -and $profileGrid.SourceLimit -eq 300 -and $key -eq 'bb') { $scale = [Math]::Abs($scale) }
            if ($scaleBy.ContainsKey($key)) {
                $x,$y = $scaleBy[$key]
                $scale = [Math]::Sqrt($ref[$x][$i] * $ref[$y][$i])
            }
            if (!($scale -gt 0)) { throw "Invalid $key normalization at ell=$($i + $First)" }
            $errors[$i] = 100 * [Math]::Abs(($rows[$key][$i] - $ref[$key][$i]) / $scale)
            if ($before) {
                $changes[$i] = 100 * [Math]::Abs(($rows[$key][$i] - $before[$key][$i]) / $scale)
            }
        }
        $worst = [Array]::IndexOf($errors, ($errors | Measure-Object -Maximum).Maximum) + $First
        [pscustomobject]@{
            File = $item
            Reference = $Reference
            Solution = $Solution
            Nodes = $meta.k_nodes
            Channel = $key
            MedianPct = Get-Median $errors
            P95Pct = $errors[$percentile95]
            MaxPct = $errors[-1]
            WorstEll = $worst
            MedianStepPct = if ($before) { Get-Median $changes }
            P95StepPct = if ($before) { $changes[$percentile95] }
            MaxStepPct = if ($before) { $changes[-1] }
        }
    }
    $before = $rows
}
