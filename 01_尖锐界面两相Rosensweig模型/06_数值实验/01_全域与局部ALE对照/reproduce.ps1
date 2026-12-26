param([string]$Package = 'D:\CelianFile\ferrofluid_codex_package\ale_fealpy')
$ErrorActionPreference = 'Stop'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:PYTHONUTF8 = '1'
$python = Join-Path (Split-Path -Parent $Package) '.venv\Scripts\python.exe'
$driver = Join-Path $PSScriptRoot 'compare.py'
$data = Join-Path $PSScriptRoot 'results'
function Invoke-Comparison([string]$Mode, [string]$Name, [string[]]$Options = @()) {
    $file = Join-Path $data ($Name + '.csv')
    & $python -B -u $driver --package $Package --mode $Mode --output $file @Options
    if ($LASTEXITCODE -ne 0) { throw "Failed run $Name" }
}
Invoke-Comparison local verify-early @('--steps','12','--validate')
Invoke-Comparison global global-a
Invoke-Comparison local local-a
Invoke-Comparison local local-b
Invoke-Comparison global global-b
Invoke-Comparison global global-c
Invoke-Comparison local local-c
Invoke-Comparison local local-same-velocity @('--legacy-grid-velocity')
Invoke-Comparison local verify-all @('--validate')
& $python -B (Join-Path $PSScriptRoot 'summarize.py')
if ($LASTEXITCODE -ne 0) { throw 'Summary failed' }
