#Requires -Version 7.0
<#
.SYNOPSIS
Build and qualify Flow. Add -CambReference to refresh the CAMB source on Windows or Linux x64; designed only for porting purposes.
.EXAMPLE
.\build.ps1 -CambReference -Workers 8
#>
param(
    [switch]$CambReference,
    [ValidateRange(1, 256)][int]$Workers = [Math]::Max(1, [Environment]::ProcessorCount)
)
Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$windows = $env:OS -eq 'Windows_NT'
$objDirectory = Join-Path $PSScriptRoot 'obj'
$toolsDirectory = Join-Path $PSScriptRoot '.tools'
$binDirectory = Join-Path $PSScriptRoot 'bin'
$buildDirectory = Join-Path $objDirectory 'build'

# Honor PATH order even when Visual Studio and the shell both add a tool.
# Get-Command -CommandType Application can otherwise return several paths.
function Resolve-FlowCompiler {
    $compiler = Get-Command gcc -CommandType Application -ErrorAction SilentlyContinue | Select-Object -First 1
    if ($compiler) { return $compiler.Source }
    elseif ($windows) {
        return InstallMinGW
    }
    throw '36 significant digits require GCC with static libquadmath. Add the native compiler directory to PATH.'
}
function DownloadVerifiedFile($url, $hash, $destination) {
    $pending = "$destination.download"
    try {
        Write-Host "Downloading $url" -ForegroundColor Cyan
        Invoke-WebRequest -UseBasicParsing -Uri $url -OutFile $pending -ErrorAction Stop
        if ((Get-FileHash -LiteralPath $pending).Hash -ne $hash) {
            throw "SHA-256 verification failed for $url expected $hash, got $((Get-FileHash -LiteralPath $pending).Hash)"
        }
        Move-Item -LiteralPath $pending -Destination $destination -Force -ErrorAction Stop
    }
    finally {
        if (Test-Path -LiteralPath $pending) { Remove-Item -LiteralPath $pending }
    }
}

function InstallClangFormatter($destination, $toolName) {
    # A wheel is a ZIP archive. Extract the tool without installing a package.
    $baseUrl = 'https://files.pythonhosted.org/packages'
    if ($windows) {
        $url = "$baseUrl/7b/67/b91fb3483ca5cdb468fa5e72d836736de5ec29154cc3f58718de6192bc12/clang_format-23.1.5-py2.py3-none-win_amd64.whl"
        $hash = '18a4a1a698dd52ed4e288c97d99e93910f8f9d0128b266f65021ecf39c85d034'
    }
    else {
        $url = "$baseUrl/0e/cc/06adcfb7dfaea4d2c1929202021d4afcdc26915fc0c72d63855da553/clang_format-23.1.5-py2.py3-none-manylinux_2_27_x86_64.manylinux_2_28_x86_64.whl"
        $hash = 'd97ce49911ba8c89ef3f3c0735a9c7818e4780ab4812c67d1c5fcd829d16ae52'
    }
    $archive = "$destination.whl"
    $pending = "$destination.download"
    try {
        DownloadVerifiedFile $url $hash $archive
        Add-Type -AssemblyName System.IO.Compression.FileSystem
        $zip = [IO.Compression.ZipFile]::OpenRead($archive)
        try {
            $entry = $zip.GetEntry("clang_format/data/bin/$toolName")
            if (!$entry) { throw "ClangFormat archive is missing $toolName." }
            [IO.Compression.ZipFileExtensions]::ExtractToFile($entry, $pending, $true)
        }
        finally {
            $zip.Dispose()
        }
        if (!$windows) {
            & chmod +x $pending
            if ($LASTEXITCODE -ne 0) { throw 'Could not make ClangFormat executable.' }
        }
        Move-Item -LiteralPath $pending -Destination $destination -Force -ErrorAction Stop
    }
    finally {
        foreach ($file in $archive, $pending) {
            if (Test-Path -LiteralPath $file) { Remove-Item -LiteralPath $file }
        }
    }
}
function InstallVisualStudio() {
    $url = 'https://aka.ms/vs/stable/vs_community.exe'
    $hash = '01E2F881B815165D1EED94BAAA377BEAA9ADF44BC00F4FD44123A7A566BAF755'

    $exe = Join-Path $toolsDirectory 'vs_community.exe'
    DownloadVerifiedFile $url $hash $exe
    Write-Host "Starting VS installation" -ForegroundColor Cyan
    $vsconfigDirectory = Join-Path $toolsDirectory '.vsconfig'
    Start-Process $exe -ArgumentList "--config $vsconfigDirectory" -Wait -NoNewWindow

}

function InstallMinGW() {
    $url = 'https://github.com/msys2/msys2-installer/releases/download/2026-12-16/msys2-x86_64-20261216.exe'
    $hash = '1D2718A8800FC9D4C8A366118D45FF522D642021B41B47874CDD62FE436886E1'

    $bash = "C:\msys64\usr\bin\bash.exe"
    if (!(Test-Path -LiteralPath $bash -PathType Leaf)) {
        $msys2Exe = Join-Path $toolsDirectory 'msys2-x86_64-20261216.exe'
        DownloadVerifiedFile $url $hash $msys2Exe
        Write-Host "Starting MSYS2 installation" -ForegroundColor Cyan
        Start-Process $msys2Exe -Wait -NoNewWindow
    }

    $gcc = "C:\msys64\ucrt64\bin\gcc.exe"
    if (!(Test-Path -LiteralPath $gcc -PathType Leaf)) {
        Write-Host "Starting MinGW installation" -ForegroundColor Cyan
        & $bash -l -c "pacman -S mingw-w64-ucrt-x86_64-gcc"
    }

    return $gcc
}

function RunDoxygen() {
    if (Get-Command doxygen -ErrorAction SilentlyContinue) {
        $Doxygen = (Get-Command doxygen -CommandType Application -ErrorAction Stop | Select-Object -First 1).Source
        & $Doxygen doxyfile
    }
    else {
        $url = 'https://www.doxygen.nl/files/doxygen-1.18.0-setup.exe'
        $hash = 'd322c96ec74547bf6e77e9c538537540ccfd4ada06f1b05df06e713f668cf3c7'

        $exe = Join-Path $toolsDirectory 'doxygen-1.18.0-setup.exe'
        DownloadVerifiedFile $url $hash $exe
        Write-Host "Starting Doxygen installation" -ForegroundColor Cyan
        Start-Process $exe -Wait -NoNewWindow
    }
}

function ExtractPlanckLikelihoodData() {
    $planckDataDirectory = Join-Path $objDirectory 'planck_data'
    $archive = Join-Path $toolsDirectory 'COM_Likelihood_Data-baseline_R3.00.tar.gz'
    $expectedHash = '0B73171E3ACC671C28184466A45485A2D1C1D93676B832ABDFE688C7B04024E6'
    $archiveExists = Test-Path -LiteralPath $archive -PathType Leaf
    $lfsPointer = $archiveExists -and (Get-Item -LiteralPath $archive).Length -lt 256 -and
    (Select-String -LiteralPath $archive -SimpleMatch "oid sha256:$expectedHash" -Quiet)
    if (!$archiveExists -or $lfsPointer) {
        $url = 'https://irsa.ipac.caltech.edu/data/Planck/release_3/software/COM_Likelihood_Data-baseline_R3.00.tar.gz'
        DownloadVerifiedFile $url $expectedHash $archive
    }
    if ((Get-FileHash -LiteralPath $archive).Hash -ne $expectedHash) {
        throw 'The cached Planck PR3 archive failed verification.'
    }
    $baseline = Join-Path $planckDataDirectory 'baseline'
    $required = @(
        'plc_3.0/low_l/commander/commander_dx12_v3_2_29.clik',
        'plc_3.0/low_l/simall/simall_100x143_offlike5_EE_Aplanck_B.clik',
        'plc_3.0/low_l/simall/simall_100x143_offlike5_BB_Aplanck_B.clik',
        'plc_3.0/low_l/simall/simall_100x143_offlike5_EEBB_Aplanck_B.clik',
        'plc_3.0/hi_l/plik/plik_rd12_HM_v22_TT.clik',
        'plc_3.0/hi_l/plik/plik_rd12_HM_v22b_TTTEEE.clik',
        'plc_3.0/hi_l/plik_lite/plik_lite_v22_TT.clik',
        'plc_3.0/hi_l/plik_lite/plik_lite_v22_TTTEEE.clik',
        'plc_3.0/lensing/smicadx12_Dec5_ftl_mv2_ndclpp_p_teb_consext8.clik_lensing',
        'plc_3.0/lensing/smicadx12_Dec5_ftl_mv2_ndclpp_p_teb_consext8_CMBmarged.clik_lensing'
    )
    $missing = @($required | Where-Object { -not (Test-Path -LiteralPath (Join-Path $baseline $_) -PathType Container) })
    if ($missing.Count -eq 0) { return }

    New-Item -Path $planckDataDirectory -ItemType Directory -Force | Out-Null

    & tar -xzf $archive -C $planckDataDirectory
    if ($LASTEXITCODE -ne 0) { throw 'Could not unpack the verified Planck PR3 archive.' }

    $missing = @($required | Where-Object { -not (Test-Path -LiteralPath (Join-Path $baseline $_) -PathType Container) })
    if ($missing.Count -ne 0) { throw "Planck PR3 archive is missing $($missing -join ', ')." }
}

function RunClangFormatter() {
    $toolName = if ($windows) { 'clang-format.exe' } else { 'clang-format' }
    $formatter = Get-Command clang-format -CommandType Application -ErrorAction SilentlyContinue | Select-Object -First 1
    $formatterPath = if ($formatter) { $formatter.Source } else { Join-Path $toolsDirectory $toolName }
    if (!(Test-Path -LiteralPath $formatterPath -PathType Leaf)) {
        InstallClangFormatter $formatterPath $toolName
    }
    $style = Join-Path $PSScriptRoot '.clang-format'
    $sourceDirectories = 'source', 'include', 'tests' | ForEach-Object { Join-Path $PSScriptRoot $_ }
    $files = @(Get-ChildItem -LiteralPath $sourceDirectories -Recurse -File |
        Where-Object { $_.Extension -in '.c', '.h' } |
        ForEach-Object { $_.FullName })
    & $formatterPath "--style=file:$style" -i @files
    if ($LASTEXITCODE -ne 0) { throw 'ClangFormat failed.' }
    Write-Host "Formatted $($files.Count) C source and header files."
}

Push-Location -LiteralPath $PSScriptRoot
$originalPath = $env:PATH
try {
    $compiler = Resolve-FlowCompiler
    $env:PATH = (Split-Path -Parent $compiler) + [IO.Path]::PathSeparator + $env:PATH
    if ($CambReference) {
        $scripts = Join-Path $PSScriptRoot 'tests/scripts'
        $workspace = & (Join-Path $scripts 'CambWorkspace.ps1')
        & (Join-Path $scripts 'CambReferenceEnter.ps1') -Workspace $workspace -Gcc $compiler
    }
    $generator = if ($windows) { 'Ninja' } else { 'Unix Makefiles' }
    $flowName = if ($windows) { 'flow.exe' } else { 'flow' }
    if ($windows) {
        # Also find CMake and Ninja when provided by Visual Studio.
        $vswhere = Join-Path $env:ProgramFiles 'Microsoft Visual Studio\Installer\vswhere.exe'
        if (!(Test-Path -LiteralPath $vswhere)) {
            $vswhere = Join-Path ${env:ProgramFiles(x86)} 'Microsoft Visual Studio\Installer\vswhere.exe'
        }
        if (Test-Path -LiteralPath $vswhere -PathType Leaf) {
            $vs = & $vswhere -latest -products '*' -requires Microsoft.VisualStudio.Component.VC.CMake.Project -property installationPath
            if ($vs) {
                $tools = Join-Path $vs 'Common7\IDE\CommonExtensions\Microsoft\CMake'
                $env:PATH += ";$tools\CMake\bin;$tools\Ninja"
            }
            else {
                InstallVisualStudio
            }
        }
        $ninjaPath = (Get-Command ninja -CommandType Application -ErrorAction Stop | Select-Object -First 1).Source
    }
    $CMake = (Get-Command cmake -CommandType Application -ErrorAction Stop | Select-Object -First 1).Source
    $CTest = (Get-Command ctest -CommandType Application -ErrorAction Stop | Select-Object -First 1).Source

    ExtractPlanckLikelihoodData
    RunClangFormatter
    RunDoxygen

    $configureArguments = @(
        '-S', '.', '-B', $buildDirectory, '-G', $generator,
        '-DCMAKE_BUILD_TYPE=Release', "-DCMAKE_C_COMPILER=$compiler"
    )
    if ($windows) { $configureArguments += "-DCMAKE_MAKE_PROGRAM=$ninjaPath" }
    & $CMake @configureArguments
    if ($LASTEXITCODE -ne 0) { throw 'Configuration failed.' }
    & $CMake --build $buildDirectory --parallel $Workers
    if ($LASTEXITCODE -ne 0) { throw 'Compilation failed.' }
    & $CMake --install $buildDirectory --prefix $binDirectory
    if ($LASTEXITCODE -ne 0) { throw 'Installation failed.' }
    $identity = & (Join-Path $binDirectory $flowName) build-check
    if ($LASTEXITCODE -ne 0 -or ($identity | ConvertFrom-Json).report_digits -ne 36) {
        throw 'Installed executable failed the 36-digit precision check.'
    }
    Write-Host $identity
    & $CTest --test-dir $buildDirectory --parallel $Workers --output-on-failure
    if ($LASTEXITCODE -ne 0) { throw 'C qualification failed.' }
}
finally {
    $env:PATH = $originalPath
    Pop-Location
}
