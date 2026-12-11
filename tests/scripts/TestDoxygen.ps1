#Requires -Version 7.0
# Generate a fresh reference and check contracts even when EXTRACT_ALL hides missing documentation.
param(
    [string]$Doxygen = 'doxygen',
    [string]$OutputDirectory = 'obj/scratch/doxygen'
)

Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
Push-Location -LiteralPath (Join-Path $PSScriptRoot '../..')
try {
    $directory = [IO.Directory]::CreateDirectory($ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($OutputDirectory))
    $path = $directory.FullName.Replace('\', '/')
    $platform = if ($IsWindows) { 'PREDEFINED += _WIN32 __MINGW32__' } else { '' }
    $OutputEncoding = [Text.UTF8Encoding]::new($false)
    $config = Get-Content -Raw -LiteralPath Doxyfile
    "$config
OUTPUT_DIRECTORY = `"$path`"
GENERATE_HTML = NO
GENERATE_XML = YES
XML_PROGRAMLISTING = NO
WARN_AS_ERROR = FAIL_ON_WARNINGS
$platform" | & $Doxygen -
    if ($LASTEXITCODE) { throw "Doxygen failed with exit code $LASTEXITCODE" }

    [xml]$index = [IO.File]::ReadAllText("$path/xml/index.xml")
    $headers = @{}
    $errors = [Collections.Generic.List[string]]::new()
    $checked = 0
    # Each constant belongs to one domain in the generated manual. Grouped
    # macros are references in the file XML, with their contracts in the group.
    $root = $index.SelectSingleNode("//compound[@kind='group'][name='flow_constants']")
    if (!$root) { throw 'No constants by domain in Doxygen output' }
    [xml]$topics = [IO.File]::ReadAllText("$path/xml/$($root.refid).xml")
    $domains = @($topics.SelectNodes('//innergroup') | ForEach-Object { $_.refid })
    $constants = $index.SelectSingleNode("//compound[@kind='file'][name='constants.h']")
    [xml]$file = [IO.File]::ReadAllText("$path/xml/$($constants.refid).xml")
    $definitions = $file.SelectNodes("//member[@kind='define'] | //memberdef[@kind='define']")
    if (!$domains.Count -or !$definitions.Count) { throw 'No domains or definitions in constants.h' }
    $groups = @($index.SelectNodes("//compound[@kind='group']") | Where-Object { $_.refid -in $domains })
    $owners = @{}
    foreach ($group in $groups) {
        foreach ($macro in $group.SelectNodes("member[@kind='define']")) {
            if ($owners[$macro.name]) { $errors.Add("Multiple domains for $($macro.name)") }
            $owners[$macro.name] = $group.name
        }
    }
    foreach ($macro in $definitions) {
        if (!$owners[$macro.name]) { $errors.Add("Missing domain for $($macro.name) in constants.h") }
    }

    # Public definitions inherit their header contract. Check the names at the declaration.
    $files = $index.SelectNodes("//compound[@kind='file']")
    $pages = @($files | Where-Object { $_.name.EndsWith('.h') })
    $pages += @($files | Where-Object { $_.name.EndsWith('.c') })
    $pages += @($index.SelectNodes("//compound[@kind='struct' or @kind='union']"))
    $pages += $groups
    foreach ($page in $pages) {
        [xml]$doc = [IO.File]::ReadAllText("$path/xml/$($page.refid).xml")
        foreach ($member in $doc.SelectNodes('//memberdef')) {
            $name = $member.name
            $type = $member.SelectSingleNode('type')?.InnerText
            if ($member.kind -eq 'function') {
                if ($page.name.EndsWith('.h')) { $headers[$name] = $true }
                elseif ($member.static -eq 'no' -and $headers[$name]) { continue }
                $parameters = @($member.SelectNodes('param/declname') | ForEach-Object { $_.InnerText })
            } elseif ($member.kind -in 'typedef', 'variable' -and $type -match '\(\s*\*\s*\)$') {
                # Doxygen stores callback arguments as text, including for structure fields.
                $type = $type.Substring(0, $type.IndexOf('(')).Trim()
                $arguments = $member.SelectSingleNode('argsstring').InnerText
                $parameters = @([regex]::Matches($arguments, '\b(?!void\b)\w+(?=\s*[,\)])') |
                    ForEach-Object { $_.Value })
            } elseif ($member.kind -eq 'define' -and ($page.name.EndsWith('.h') -or $page.refid -in $domains)) {
                if (!$member.SelectSingleNode('param')) {
                    if ($page.refid -in $domains -and !$member.SelectSingleNode('briefdescription').InnerText.Trim()) {
                        $errors.Add("Missing description of $name in $($page.name)")
                    }
                    continue
                }
                $parameters = @($member.SelectNodes('param/defname') | ForEach-Object { $_.InnerText })
            } else { continue }

            $checked++
            $where = "$($member.location.file)($($member.location.line)) $name"
            if (!$member.SelectSingleNode('briefdescription').InnerText.Trim()) {
                $errors.Add("$where needs a summary")
            }
            $items = $member.SelectNodes('.//parameterlist[@kind="param"]/parameteritem')
            $documented = @($items | ForEach-Object { $_.SelectSingleNode('.//parametername').InnerText })
            if (($parameters -join ',') -cne ($documented -join ',')) {
                $errors.Add("$where expects @param [$($parameters -join ', ')] and documents [$($documented -join ', ')]")
            }
            foreach ($item in $items) {
                if (!$item.SelectSingleNode('parameterdescription').InnerText.Trim()) {
                    $errors.Add("$where has an empty @param description")
                }
            }
            $returns = $member.SelectNodes('.//simplesect[@kind="return"]')
            if ($type -eq 'void') {
                if ($returns.Count) { $errors.Add("$where has a return description for a void function") }
            } elseif ($returns.Count -ne 1 -or !$returns[0].InnerText.Trim()) {
                $errors.Add("$where needs one nonempty @return")
            }
        }
    }
    if (!$headers.Count) { throw 'No public C functions in Doxygen output' }
    if ($errors.Count) { throw ($errors -join [Environment]::NewLine) }
    Write-Output "Checked $checked C contracts including $($headers.Count) header functions, $($definitions.Count) constants in $($domains.Count) domains."
} finally {
    Pop-Location
}
