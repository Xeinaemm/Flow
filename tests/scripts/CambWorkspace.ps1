#Requires -Version 7.0
# Print the local CAMB validation directory. -Use records a directory after
# the user moves it. The pointer contains one path and is never executed.
[CmdletBinding(SupportsShouldProcess)]
param([ValidateNotNullOrEmpty()][string]$Use)

Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent (Split-Path -Parent $PSScriptRoot)
$pointer = Join-Path $root '.tools/obj.path'
$default = Join-Path $root 'obj'

if ($PSBoundParameters.ContainsKey('Use')) {
    $directory = Get-Item -LiteralPath $Use
    if ($directory -isnot [IO.DirectoryInfo]) {
        throw 'Choose an existing filesystem directory for the validation workspace.'
    }
    if ($PSCmdlet.ShouldProcess($pointer, "Record validation directory $($directory.FullName)")) {
        $null = [IO.Directory]::CreateDirectory((Split-Path -Parent $pointer))
        Set-Content -LiteralPath $pointer -Value $directory.FullName -Encoding utf8
    }
    return $directory.FullName
}

if (!(Test-Path -LiteralPath $pointer -PathType Leaf)) { return $default }

$path = [IO.File]::ReadAllText($pointer).Trim()
if (![IO.Path]::IsPathFullyQualified($path) -or ![IO.Directory]::Exists($path)) {
    throw "Validation directory unavailable. Run tests/scripts/CambWorkspace.ps1 -Use with its current location or pass -Output."
}
return $path
