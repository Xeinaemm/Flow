# Standalone scalar C build.
Set-StrictMode -Version Latest
$windows = $env:OS -eq 'Windows_NT'
$objDirectory = Join-Path $PSScriptRoot 'obj'
$toolsDirectory = Join-Path $PSScriptRoot '.tools'
$binDirectory = Join-Path $PSScriptRoot 'bin'

function DownloadVerifiedFile($url, $hash, $destination) {
	$pending = "$destination.download"
	try {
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
	# A wheel is a ZIP archive. Extract the tool without installing a package.
	$url = 'https://aka.ms/vs/stable/vs_community.exe'
	$hash = '01E2F881B815165D1EED94BAAA377BEAA9ADF44BC00F4FD44123A7A566BAF755'

	$vsCommunityExe = Join-Path $toolsDirectory 'vs_community.exe'
	DownloadVerifiedFile $url $hash $vsCommunityExe
	Write-Host "Starting VS installation" -ForegroundColor Cyan
	$vsconfigDirectory = Join-Path $toolsDirectory '.vsconfig'
	Start-Process $vsCommunityExe -ArgumentList "--config $vsconfigDirectory" -Wait -NoNewWindow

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
	$formatter = Get-Command clang-format -CommandType Application -ErrorAction SilentlyContinue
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

try {
	# $re = ([regex]::Escape((Join-Path $objDirectory 'planck_data'))) -join '|'

	# Get-ChildItem -Path $objDirectory -Recurse -Force |
	# 	Where-Object { $_.FullName -notmatch "^$re" } |
	# 	Remove-Item -Force -Recurse -ErrorAction SilentlyContinue

	ExtractPlanckLikelihoodData

	$parallelJobs = [Math]::Max(1, [Environment]::ProcessorCount)
	$generator = 'Unix Makefiles'
	$flowName = 'flow'
	if ($windows) {
		$generator = 'Ninja'
		$flowName = 'flow.exe'
		$vs = $null
		$vswhere = Join-Path ${env:ProgramFiles(x86)} 'Microsoft Visual Studio\Installer\vswhere.exe'
		if (Test-Path -LiteralPath $vswhere) {
			$paths = @(& $vswhere -latest -products '*' -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath)
			if ($LASTEXITCODE -ne 0) { throw 'vswhere failed.' }
			if ($paths.Count -gt 0) { $vs = $paths[0].Trim() }
		}
		else {
			InstallVisualStudio
		}

		$ninjaPath = Join-Path $vs 'Common7\IDE\CommonExtensions\Microsoft\CMake\Ninja\ninja.exe'
		$CMake = Join-Path $vs 'Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe'
		$CTest = Join-Path $vs 'Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe'
		$devShell = Join-Path $vs 'Common7\Tools\Launch-VsDevShell.ps1'
		if (-not (Test-Path -LiteralPath $ninjaPath) -or
			-not (Test-Path -LiteralPath $CMake) -or
			-not (Test-Path -LiteralPath $CTest) -or
			-not (Test-Path -LiteralPath $devShell)) {
			throw 'Install x64 MSVC Build Tools, the Windows SDK, and Ninja, then rerun from x64 Developer PowerShell.'
		}

		& $devShell -Arch amd64 -HostArch amd64 -SkipAutomaticLocation
	}
	else {
		$CMake = (Get-Command cmake -CommandType Application -ErrorAction Stop).Source
		$CTest = (Get-Command ctest -CommandType Application -ErrorAction Stop).Source
	}

	RunClangFormatter

	$configureArguments = @(
		'-S', '.', '-B', $objDirectory, '-G', $generator,
		'-DCMAKE_BUILD_TYPE=Release',
		"-DTASK_WORKERS=$parallelJobs",
		"-DTASK_TIMEOUT=1800"
	)
	if ($windows) { $configureArguments += "-DCMAKE_MAKE_PROGRAM=$ninjaPath" }
	& $CMake @configureArguments
	if ($LASTEXITCODE -ne 0) { throw 'Configuration failed.' }
	& $CMake --build $objDirectory --parallel $parallelJobs
	if ($LASTEXITCODE -ne 0) { throw 'Compilation failed.' }
	& $CMake --install $objDirectory --prefix $binDirectory
	if ($LASTEXITCODE -ne 0) { throw 'Installation failed.' }
	& (Join-Path $binDirectory $flowName) build-check
	if ($LASTEXITCODE -ne 0) { throw 'Installed executable-pair verification failed.' }
	& $CTest --test-dir $objDirectory --parallel $parallelJobs --output-on-failure
	if ($LASTEXITCODE -ne 0) { throw 'C qualification failed.' }
}
finally {
	Pop-Location
}
