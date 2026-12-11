#Requires -Version 7.0
<#
.SYNOPSIS
Download both master branches, build the independent CAMB shared library and export all controls.
.DESCRIPTION
Called once by the reference build. Only camb-master and exports in the
validation workspace are disposable. The Fortran toolchain cache is separate.
#>
[CmdletBinding()]
param(
    [Parameter(Mandatory)][string]$Workspace,
    [Parameter(Mandatory)][string]$Gcc
)
Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'

# Edit these three lists. Names match at any depth, without wildcards.
# The empty extension keeps Makefiles and LICENSE. The DLL and build record
# are created after filtering the download.
$keepTypes = @('', '.py', '.f90', '.ini', '.md', '.rst', '.ipynb', '.dat', '.txt')
$removeFolders = @('.agents', '.devcontainer', '.github', '.binder', '.githooks', '.vscode')
$removeFiles = @('CLAUDE.md', 'AGENTS.md', 'CONTRIBUTING.md', 'LICENCE.txt')

# Fetch into a new bare repository each time. Archive the fetched commit so
# no checkout, hooks, remote configuration or cached branch reaches the build.
function Get-MasterArchive([string]$Project, [string]$Work, [string]$Destination) {
    $repository = Join-Path $Work "$Project.git"
    $archive = Join-Path $Work "$Project.zip"
    $url = "https://github.com/cmbant/$Project.git"
    Write-Host "Downloading $Project master"
    & git init --quiet --bare $repository
    if ($LASTEXITCODE) { throw "Cannot prepare $Project download" }
    & git -C $repository -c http.lowSpeedTime=45 -c http.lowSpeedLimit=1000 fetch --quiet --depth=1 --no-tags $url refs/heads/master
    if ($LASTEXITCODE) { throw "Cannot download $url master" }
    $commit = & git -C $repository rev-parse --verify 'FETCH_HEAD^{commit}'
    if ($LASTEXITCODE -or $commit -notmatch '^[a-f0-9]{40}$') { throw "Cannot verify $Project master" }
    & git -C $repository archive --format=zip "--output=$archive" $commit
    if ($LASTEXITCODE) { throw "Cannot archive $Project" }
    [IO.Compression.ZipFile]::ExtractToDirectory($archive, $Destination)
    return $commit
}

function Remove-CambDirectory([string]$Parent, [string]$Name) {
    $path = Join-Path $Parent $Name
    if (!(Test-Path -LiteralPath $path)) { return }
    $directory = Get-Item -LiteralPath $path -Force
    if (!$directory.PSIsContainer -or $directory.Parent.FullName -ne $Parent -or
        $directory.Name -ne $Name -or $directory.Attributes.HasFlag([IO.FileAttributes]::ReparsePoint)) {
        throw "Unexpected reference directory $path"
    }
    Remove-Item -LiteralPath $directory.FullName -Recurse -Force
}

function Clear-CambSource([string]$Directory) {
    foreach ($item in Get-ChildItem -LiteralPath $Directory -Force) {
        if ($item.Attributes.HasFlag([IO.FileAttributes]::ReparsePoint)) { throw "Unexpected link at $($item.FullName)" }
        if ($item.PSIsContainer) {
            if ($item.Name -in $removeFolders) {
                Remove-CambDirectory $Directory $item.Name
            }
            else {
                Clear-CambSource $item.FullName
                if ($item.GetFileSystemInfos().Length -eq 0) { $item.Delete() }
            }
        }
        elseif ($item.Name -in $removeFiles -or $item.Extension -notin $keepTypes) {
            Remove-Item -LiteralPath $item.FullName -Force
        }
    }
}

# On a Flow machine with only MSYS2 GCC, unpack the matching frontend beside
# the build cache. Do not install packages or change the machine's PATH.
function Get-LocalFortran([string]$GccBin, [string]$Workspace) {
    $prefix = Split-Path $GccBin
    $msys = Split-Path $prefix
    $pacman = Join-Path $msys 'usr/bin/pacman.exe'
    $tar = Join-Path $msys 'usr/bin/bsdtar.exe'
    if ((Split-Path $prefix -Leaf) -ne 'ucrt64' -or !(Test-Path $pacman) -or !(Test-Path $tar)) {
        throw 'Add a 64-bit MinGW gfortran.exe to PATH or install MSYS2 UCRT64 GCC.'
    }
    $version = & (Join-Path $GccBin 'gcc.exe') -dumpfullversion
    $triple = 'x86_64-w64-mingw32'
    $target = "lib/gcc/$triple/$version"
    $package = 'mingw-w64-ucrt-x86_64'
    $installed = & $pacman -Q "$package-gcc"
    if ($LASTEXITCODE -or $installed -notmatch ' (\d+\.\d+\.\d+-\d+)$') { throw 'Cannot identify MSYS2 GCC.' }
    $release = $Matches[1]
    $cache = [IO.Directory]::CreateDirectory((Join-Path $Workspace "scratch/toolchain/gfortran-$release")).FullName
    $local = Join-Path $cache 'ucrt64'
    $packages = & $pacman -Sp --print-format '%f %h' "$package-gcc-fortran" "$package-libgfortran" "$package-libgomp"
    if ($LASTEXITCODE) { throw 'Cannot resolve the Fortran packages in the local MSYS2 database. Add gfortran.exe to PATH.' }
    foreach ($line in $packages) {
        $file, $digest = $line.Split(' ')
        if ($file -notmatch '^mingw-w64-ucrt-x86_64-(gcc-fortran|libgfortran|libgomp|libquadmath)-([0-9.]+-\d+)-any\.pkg\.tar\.zst$' -or
            $Matches[2] -ne $release -or $digest -notmatch '^[a-f0-9]{64}$') {
            throw "MSYS2 package does not match installed GCC $release. Add gfortran.exe to PATH or update GCC and the database together."
        }
        $path = Join-Path $cache $file
        if (!(Test-Path -LiteralPath $path) -or (Get-FileHash -LiteralPath $path).Hash -ne $digest) {
            $uri = "https://repo.msys2.org/mingw/ucrt64/$file"
            Invoke-WebRequest -Uri $uri -OutFile $path
            if ((Get-FileHash -LiteralPath $path).Hash -ne $digest) { throw "SHA-256 mismatch for $file" }
        }
        Push-Location -LiteralPath $cache
        try {
            & $tar -xf $file ucrt64
            if ($LASTEXITCODE) { throw "Cannot unpack $file" }
        }
        finally { Pop-Location }
    }
    return @{
        Driver = Join-Path $local 'bin/gfortran.exe'
        Flags  = @("-B$local/$target/", "-B$prefix/$target/", "-B$prefix/lib/", "-B$GccBin/", "-L$prefix/lib", "-L$local/lib")
    }
}

# Read only simple source lists, without running shell commands from Makefiles.
function Get-SourceList([string]$Directory, [string]$Makefile, [string]$Variable) {
    $text = [IO.File]::ReadAllText((Join-Path $Directory $Makefile)) -replace '\\\r?\n', ' '
    $variables = @{}
    foreach ($line in $text -split '\r?\n') {
        if ($line -match '^(\w+)\s*\??=\s*([^#]+)') { $variables[$Matches[1]] = $Matches[2].Trim() }
    }
    if (!$variables[$Variable]) { throw "Missing $Variable in $Makefile" }
    $list = $variables[$Variable] -replace '\$\((\w+)\)', {
        $key = $_.Groups[1].Value
        if (!$variables[$key]) { throw "Missing source variable $key" }
        $variables[$key]
    }
    foreach ($name in $list -split '\s+') {
        # The upstream Windows DLL build omits the optional BLAS/LAPACK wrapper.
        if ($name -eq 'MatrixUtils.f90') { continue }
        if ($name -notmatch '^\w+(\.f90)?$') { throw "Unsupported source entry $name" }
        if (!$name.EndsWith('.f90')) { $name += '.f90' }
        $path = Join-Path $Directory $name
        if (!(Test-Path -LiteralPath $path -PathType Leaf)) { throw "Missing reference source $path" }
        $path
    }
}

# Read compiler offsets instead of guessing the size of private CAMB fields.
function Get-CambLayout([string]$Objdump, [string]$Object, [string]$Type, [string[]]$Fields) {
    $dump = (& $Objdump -Wi $Object) -join [Environment]::NewLine
    if ($LASTEXITCODE) { throw 'Cannot inspect CAMBparams layout.' }
    $start = [regex]::Match($dump, "(?m)DW_AT_name\s+:[^\r\n]*\b$Type\r?\n[^\r\n]*DW_AT_byte_size\s*:\s*(\d+)")
    if (!$start.Success) { throw "Cannot identify the $Type type." }
    $layout = [ordered]@{ size = [int]$start.Groups[1].Value }
    $members = ($dump.Substring($start.Index) -split 'Abbrev Number: 0', 2)[0]
    foreach ($key in $Fields) {
        $pattern = "(?m)DW_AT_name\s+:[^\r\n]*\b$key\r?\n(?:[^\r\n]*\r?\n){0,8}?[^\r\n]*DW_AT_data_member_location\s*:\s*(\d+)"
        $member = [regex]::Match($members, $pattern)
        if (!$member.Success -or [int]$member.Groups[1].Value -ge $layout.size) { throw "Cannot locate $Type%$key" }
        $layout[$key] = [int]$member.Groups[1].Value
    }
    return $layout
}

function New-CambLibrary([string]$Source, [string]$Work, [string]$Workspace, [string]$GccBin, [string]$LibraryName) {
    $previousPath = $env:PATH
    Push-Location -LiteralPath $Work
    try {
        $env:PATH = $GccBin + [IO.Path]::PathSeparator + $env:PATH
        $flags = @()
        $gfortranName = if ($IsWindows) { 'gfortran.exe' } else { 'gfortran' }
        $objdumpName = if ($IsWindows) { 'objdump.exe' } else { 'objdump' }
        $command = Get-Command $gfortranName -CommandType Application -ErrorAction SilentlyContinue | Select-Object -First 1
        if ($command) {
            $Compiler = $command.Source
        }
        elseif ($IsWindows) {
            $tool = Get-LocalFortran $GccBin $Workspace
            $Compiler = $tool.Driver
            $flags = $tool.Flags
        }
        else {
            throw 'Install a 64-bit GNU Fortran compiler (gfortran) and add it to PATH.'
        }
        $env:PATH = (Split-Path -Parent $Compiler) + [IO.Path]::PathSeparator + $env:PATH
        $objdumpCommand = Get-Command $objdumpName -CommandType Application -ErrorAction SilentlyContinue | Select-Object -First 1
        if (!$objdumpCommand) { throw "Missing $objdumpName. Install GNU binutils and add it to PATH." }
        $objdump = $objdumpCommand.Source
        $machine = & $Compiler -dumpmachine
        if ($IsWindows -and $machine -ne 'x86_64-w64-mingw32') {
            throw 'Expected a 64-bit MinGW Fortran compiler.'
        }
        elseif (!$IsWindows -and $machine -notmatch '^x86_64-.*linux') {
            throw "Expected a 64-bit Linux x86-64 Fortran compiler, got '$machine'."
        }
        $version = (& $Compiler --version)[0]
        $fortran = Join-Path $Source 'fortran'
        $forutils = Join-Path $Source 'forutils'
        $files = @(Get-SourceList $forutils 'Makefile' 'SRCS') + @(Get-SourceList $fortran 'Makefile_main' 'SOURCEFILES')
        $fingerprint = foreach ($file in $files) { (Get-FileHash -LiteralPath $file).Hash }
        $bytes = [Text.Encoding]::ASCII.GetBytes(($fingerprint -join ''))
        $digest = [Security.Cryptography.SHA256]::Create()
        try { $sourceHash = [BitConverter]::ToString($digest.ComputeHash($bytes)).Replace('-', '') }
        finally { $digest.Dispose() }
        $flags += @('-cpp', '-fopenmp', '-fmax-errors=4', "-I$fortran", "-I$forutils")
        $linkFlags = if ($IsWindows) {
            @('-shared', '-static', '-O3', '-Wl,--no-insert-timestamp')
        }
        else {
            @('-shared', '-fPIC', '-O3')
        }
        $library = Join-Path $Work $LibraryName
        Write-Verbose "Building $($files.Count) reference modules with $version"
        & $Compiler @flags @linkFlags @files -o $library
        if ($LASTEXITCODE -or !(Test-Path $library)) { throw 'CAMB shared library compilation failed.' }
        & $Compiler @flags -c -g -gdwarf-4 (Join-Path $fortran 'model.f90') -o layout.o
        if ($LASTEXITCODE) { throw 'CAMB layout compilation failed.' }
        $layout = Get-CambLayout $objdump 'layout.o' cambparams @('max_l', 'darkenergy', 'min_l_logl_sampling', 'sourcewindows', 'recomb', 'reion')
        & $Compiler @flags -c -g -gdwarf-4 (Join-Path $fortran 'DarkEnergyQuintessence.f90') -o field.o
        if ($LASTEXITCODE) { throw 'Quintessence layout compilation failed.' }
        $field = Get-CambLayout $objdump 'field.o' tquintessence @('sampled_a', 'phi_a', 'phidot_a')
        $early = Get-CambLayout $objdump 'field.o' tearlyquintessence @(
            'n', 'f', 'm', 'theta_i', 'frac_lambda0', 'use_zc', 'zc', 'fde_zc', 'npoints', 'min_steps_per_osc', 'fde')
        & $Compiler @flags -c -g -gdwarf-4 (Join-Path $fortran 'results.f90') -o results-layout.o
        if ($LASTEXITCODE) { throw 'CAMB results layout compilation failed.' }
        $data = Get-CambLayout $objdump 'results-layout.o' cambdata @(
            'cp', 'thermoderivedparams', 'tau0', 'timesteps', 'scalartimesources', 'cldata')
        $sampling = [ordered]@{
            ranges   = Get-CambLayout $objdump 'results-layout.o' tranges @('npoints', 'points', 'dpoints')
            source   = Get-CambLayout $objdump 'results-layout.o' ttimesources @('evolve_q')
            spectra  = Get-CambLayout $objdump 'results-layout.o' tcldata @('ctransscal', 'ctranstens', 'ctransvec')
            transfer = Get-CambLayout $objdump 'results-layout.o' cltransferdata @('q')
        }
        & $Compiler @flags -c -g -gdwarf-4 (Join-Path $fortran 'reionization.f90') -o reionization-layout.o
        if ($LASTEXITCODE) { throw 'CAMB reionization layout compilation failed.' }
        $reion = Get-CambLayout $objdump 'reionization-layout.o' tbasetauwithhereionization @('redshift')
        $results = [IO.File]::ReadAllText((Join-Path $fortran 'results.f90'))
        if ($results -notmatch '(?i)\bTransfer_max\s*=\s*(Transfer_\w+)') { throw 'Cannot identify Transfer_max.' }
        $lastField = $Matches[1]
        if ($results -notmatch "(?i)\b$lastField\s*=\s*(\d+)") { throw "Cannot identify $lastField." }
        $columns = [int]$Matches[1]
        if ($columns -ne 15) { throw "Unsupported CAMB Transfer_max = $columns" }
        $symbolArgs = if ($IsWindows) { @('-p', $library) } else { @('-T', $library) }
        $symbols = (& $objdump @symbolArgs) -join [Environment]::NewLine
        if ($LASTEXITCODE) { throw "Cannot inspect CAMB exports in $LibraryName." }
        foreach ($name in '__camb_MOD_camb_readparamfile', '__handles_MOD_cambdata_gettransfers', '__handles_MOD_cambdata_cltransferdata') {
            if (!$symbols.Contains($name)) { throw "Missing CAMB export $name" }
        }
        if ($IsWindows -and $symbols -match '(?i)DLL Name:\s*lib(gfortran|gomp|gcc|quadmath|winpthread)') { throw 'Non-static GCC runtime in CAMB DLL.' }
        $config = [IO.File]::ReadAllText((Join-Path $fortran 'config.f90'))
        if ($config -notmatch "(?im)parameter\s*::\s*version\s*=\s*'([^']+)'") { throw 'Cannot determine CAMB version.' }
        [ordered]@{
            version         = $Matches[1]
            compiler        = $version
            sha256          = (Get-FileHash $library).Hash
            source_sha256   = $sourceHash
            transfer_fields = $columns
            layout          = $layout
            data            = $data
            sampling        = $sampling
            reionization    = $reion
            quintessence    = $field
            early           = $early
        }
    }
    finally {
        $env:PATH = $previousPath
        Pop-Location
    }
}

if ((!$IsWindows -and !$IsLinux) -or [IntPtr]::Size -ne 8) {
    throw 'The reference library requires 64-bit Windows or Linux.'
}
$libraryName = if ($IsWindows) { 'cambdll.dll' } else { 'libcambdll.so' }
$Workspace = [IO.Directory]::CreateDirectory($Workspace).FullName
$root = Join-Path $Workspace 'camb-master'
$staging = '.camb-' + [Guid]::NewGuid().ToString('N')
$work = Join-Path $Workspace $staging
$source = Join-Path $work 'camb-master'
$lock = [IO.FileStream]::new((Join-Path $Workspace '.camb.lock'), [IO.FileMode]::CreateNew,
    [IO.FileAccess]::Write, [IO.FileShare]::None, 1, [IO.FileOptions]::DeleteOnClose)
try {
    $null = [IO.Directory]::CreateDirectory($work)
    $camb = Get-MasterArchive 'CAMB' $work $source
    $forutils = Get-MasterArchive 'forutils' $work (Join-Path $source 'forutils')
    Write-Host "CAMB $camb, ForUtils $forutils"
    Remove-CambDirectory $Workspace 'camb-master'
    Remove-CambDirectory $Workspace 'exports'
    Clear-CambSource $source
    [IO.Directory]::Move($source, $root)

    Write-Host "Building $libraryName"
    $metadata = New-CambLibrary $root $work $Workspace (Split-Path -Parent $Gcc) $libraryName
    $metadata.camb = $camb
    $metadata.forutils = $forutils
    $runtime = Join-Path $root 'camb'
    $template = Join-Path $root 'fortran/HighLExtrapTemplate_lenspotentialCls.dat'
    $metadata.template_sha256 = (Get-FileHash -LiteralPath $template).Hash
    Copy-Item -LiteralPath $template -Destination $runtime -Force
    Move-Item -LiteralPath (Join-Path $work $libraryName) -Destination $runtime
    $metadata | ConvertTo-Json -Depth 4 | Set-Content -LiteralPath (Join-Path $runtime 'reference.json') -Encoding utf8

    & (Join-Path $PSScriptRoot 'CambReferenceExport.ps1') -Workspace $Workspace
}
finally {
    $lock.Dispose()
    Remove-CambDirectory $Workspace $staging
}
