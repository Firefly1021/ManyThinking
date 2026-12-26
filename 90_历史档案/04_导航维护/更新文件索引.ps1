# 从项目根目录重新生成本地 HTML 的文件索引。仅更新内嵌的路径清单。
$ErrorActionPreference = 'Stop'
$base = (Get-Item -LiteralPath $PSScriptRoot).Parent.Parent.FullName
$page = Join-Path $base '00_项目导航.html'
$ledger = Join-Path $base '90_历史档案\02_阶段性备份\2026-12-16_目录整理\新旧路径对照表.csv'
if (-not (Test-Path -LiteralPath $page -PathType Leaf) -or -not (Test-Path -LiteralPath $ledger -PathType Leaf)) { throw '未找到项目导航或原路径对照表。' }
if ((Get-Item -LiteralPath $page).Attributes -band [IO.FileAttributes]::ReparsePoint) { throw '导航首页不能是重定向链接。' }
$oldPath = @{}
foreach ($entry in (Import-Csv -LiteralPath $ledger -Encoding UTF8)) { $oldPath[$entry.新路径] = $entry.原路径 }
function Get-LocalIndexItems([string]$Folder) {
    foreach ($item in (Get-ChildItem -LiteralPath $Folder -Force | Sort-Object Name)) {
        if ($item.Attributes -band [IO.FileAttributes]::ReparsePoint) { continue }
        if ($item.PSIsContainer) {
            if ($item.Name -notin @('.git','.venv','node_modules','.agents','.codex','.aws','.ssh')) { Get-LocalIndexItems $item.FullName }
        } elseif ($item.Name -notin @('desktop.ini','Thumbs.db') -and $item.FullName -ne $page) {
            $rel = $item.FullName.Substring($base.Length+1).Replace('\','/')
            [pscustomobject]@{p=$rel;o=[string]$oldPath[$rel]}
        }
    }
}
$rows = @(Get-LocalIndexItems $base)
if ($rows.Count -lt 1) { throw '文件索引为空，已保留原页面。' }
$body = [IO.File]::ReadAllText($page)
$anchors = [regex]::Match($body,'(?s)const frequent=(.*?), shortcuts=')
if (-not $anchors.Success) { throw '找不到常用文件清单。' }
$pinned = $anchors.Groups[1].Value | ConvertFrom-Json
foreach ($ref in $pinned) {
    $p = [string]$ref[0]
    $actual = if ([IO.Path]::IsPathRooted($p)) { $p } else { Join-Path $base $p }
    if (-not (Test-Path -LiteralPath $actual -PathType Leaf)) { Write-Warning "请检查常用入口 $p" }
}
$tag = '<script id="files" type="application/json">'
$start = $body.IndexOf($tag,[StringComparison]::Ordinal)
$end = $body.IndexOf('</script>', $start+$tag.Length,[StringComparison]::Ordinal)
if ($start -lt 0 -or $end -le $start -or $body.LastIndexOf($tag,[StringComparison]::Ordinal) -ne $start) { throw '无法确认索引边界。' }
$data = (ConvertTo-Json -InputObject $rows -Depth 4 -Compress).Replace('<','\u003c').Replace('>','\u003e').Replace('&','\u0026')
$updated = $body.Substring(0,$start+$tag.Length)+$data+$body.Substring($end)
if ($body -cne $updated) {
    [IO.File]::WriteAllText($page,$updated,[Text.UTF8Encoding]::new($false))
}
Write-Output "已收录 $($rows.Count) 个本地文件。重新打开项目导航即可检索。"

