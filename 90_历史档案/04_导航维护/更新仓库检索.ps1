#Requires -Version 7.0
# 新增、改名或删除公开文件后，先暂存路径变动，再运行此脚本。只更新公开检索页的文件清单。
[CmdletBinding()]
param([switch] $Check)

Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$root = (Get-Item -LiteralPath $PSScriptRoot).Parent.Parent.FullName
$page = Join-Path $root '00_仓库检索.html'
$ledger = '90_历史档案/04_导航维护/仓库文件路径对照表.csv'
$utf8 = [System.Text.UTF8Encoding]::new($false, $true)

function Read-RepositoryIndex([string[]] $GitArguments) {
    $result = & git -C $root -c core.quotepath=false @GitArguments
    if ($LASTEXITCODE -ne 0) { throw "Git 读取失败，终止生成。请先检查仓库及暂存状态。" }
    return $result
}

# 只使用已跟踪的路径和已暂存的公开对照表，避免把工作目录中的私人资料带入页面。
$oldEncoding = [Console]::OutputEncoding
try {
    [Console]::OutputEncoding = $utf8
    $files = @(Read-RepositoryIndex @('ls-files', '--stage'))
    $ignored = @(Read-RepositoryIndex @('ls-files', '--cached', '--ignored', '--exclude-standard'))
    if ($ignored.Count) { throw "索引中有被忽略规则排除的文件。请先检查公开范围。" }
    $csv = Read-RepositoryIndex @('show', ":$ledger")
}
finally {
    [Console]::OutputEncoding = $oldEncoding
}

$oldPaths = [System.Collections.Generic.Dictionary[string,string]]::new([StringComparer]::Ordinal)
foreach ($entry in ($csv | ConvertFrom-Csv)) {
    $oldPaths[$entry.新路径] = $entry.原路径
}

$seen = [System.Collections.Generic.HashSet[string]]::new([StringComparer]::Ordinal)
$rows = @(foreach ($record in $files) {
    if ($record -notmatch '^100(?:644|755) [0-9a-f]+ 0\t([^\t\r\n]+)$') {
        throw '请检查合并冲突、快捷链接或不受支持的文件类型。'
    }
    $name = $Matches[1]
    if ($name -cin @('.gitignore', '.gitattributes', '00_仓库检索.html')) { continue }
    if ($name -match '(^["/]|\\|(^|/)\.\.?(/|$))' -or -not $seen.Add($name)) {
        throw "文件路径无效或重复，无法生成检索页。"
    }
    if (-not (Test-Path -LiteralPath (Join-Path $root $name) -PathType Leaf)) {
        throw "检索文件不在工作目录中，请检查 $name"
    }
    $old = ''
    [void]$oldPaths.TryGetValue($name, [ref]$old)
    [pscustomobject][ordered]@{ p = $name; o = [string]$old }
})

$html = [IO.File]::ReadAllText($page, $utf8)
if ($html -notmatch 'const frequent=(.+?), shortcuts=') { throw '无法识别常用文件列表。' }
foreach ($item in (ConvertFrom-Json -InputObject $Matches[1] -NoEnumerate)) {
    if (-not $seen.Contains($item[0])) { throw "请先更新常用文件条目 $($item[0])" }
}

$tag = '<script id="files" type="application/json">'
$at = $html.IndexOf($tag, [StringComparison]::Ordinal)
if ($at -lt 0 -or $at -ne $html.LastIndexOf($tag, [StringComparison]::Ordinal)) {
    throw '无法确定唯一的仓库清单。'
}
$begin = $at + $tag.Length
$end = $html.IndexOf('</script>', $begin, [StringComparison]::Ordinal)
if ($end -lt 0) { throw '文件清单缺少结束标签。' }
$json = (ConvertTo-Json -InputObject $rows -Compress).Replace('<','\u003c').Replace('>','\u003e').Replace('&','\u0026')
$nextHtml = $html.Substring(0, $begin) + $json + $html.Substring($end)
if (-not $html.Equals($nextHtml, [StringComparison]::Ordinal)) {
    if ($Check) { throw '离线检索页需要更新。' }
    [IO.File]::WriteAllText($page, $nextHtml, $utf8)
}
Write-Output "仓库检索页与 Git 索引一致，共 $($rows.Count) 个文件。"
