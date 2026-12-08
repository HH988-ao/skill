# sync.ps1 - 把 WorkBuddy skill 源目录同步到常驻克隆并推送到 GitHub
# 用法：
#   .\sync.ps1 -Skill topo-mosaic -Message "修复 xxx"
#   .\sync.ps1 -Skill topo-mosaic -Message "修复 xxx" -DryRun   # 只看差异，不提交
param(
    [Parameter(Mandatory = $true)][string]$Skill,
    [string]$Message = "",
    [switch]$DryRun
)

$ErrorActionPreference = "Stop"
$hub = Join-Path $PSScriptRoot $Skill
$src = Join-Path $env:USERPROFILE ".workbuddy\skills\$Skill"

if (-not (Test-Path (Join-Path $src "SKILL.md"))) { throw "源目录缺少 SKILL.md：$src" }
if (-not (Test-Path (Join-Path $PSScriptRoot ".git"))) { throw "常驻克隆不存在：$PSScriptRoot" }

Set-Location $PSScriptRoot

# 1. 先拉最新，避免基于旧版覆盖
git pull --ff-only origin main
if ($LASTEXITCODE -ne 0) { throw "git pull 失败（可能有冲突或本地未提交改动），已停止" }

# 2. 拷贝：源目录 -> 常驻克隆（镜像式覆盖，排除 .git）
if (-not (Test-Path $hub)) { New-Item -ItemType Directory -Path $hub | Out-Null }
robocopy $src $hub /MIR /XD ".git" /NFL /NDL /NJH /NJS /NP | Out-Null
if ($LASTEXITCODE -ge 8) { throw "robocopy 失败，退出码 $LASTEXITCODE" }

# 3. 看差异
git add -A
$stat = git diff --cached --stat
if (-not $stat) {
    Write-Host "无变化，与远程一致，不需要提交。"
    exit 0
}
Write-Host "=== 待提交差异 ==="
git diff --cached --stat

if ($DryRun) {
    git reset -q
    Write-Host "DryRun：已撤销暂存，未提交。"
    exit 0
}

if (-not $Message) { throw "有改动但未提供 -Message，已停止（暂存保留，可手动检查）" }

# 4. 提交并推送
git commit -q -m $Message
git push origin main
if ($LASTEXITCODE -ne 0) { throw "git push 失败" }
Write-Host "已推送：$(git log --oneline -1)"
