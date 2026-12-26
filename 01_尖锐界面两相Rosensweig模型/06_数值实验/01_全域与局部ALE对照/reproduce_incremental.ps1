param([string]$Package = 'D:\CelianFile\ferrofluid_codex_package\ale_fealpy')
$ErrorActionPreference = 'Stop'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:PYTHONUTF8 = '1'
$python = Join-Path (Split-Path -Parent $Package) '.venv\Scripts\python.exe'
$driver = Join-Path $PSScriptRoot 'compare.py'
$results = Join-Path $PSScriptRoot 'incremental-results'
function Invoke-Run([string]$Mode, [string]$Name, [string[]]$Options = @()) {
    & $python -B -u $driver --package $Package --mode $Mode --output (Join-Path $results "$Name.csv") @Options
    if ($LASTEXITCODE -ne 0) { throw "Failed run $Name" }
}
Invoke-Run local local-a
Invoke-Run global global-a
Invoke-Run incremental smoke @('--steps','6','--validate')
Invoke-Run incremental incremental-a
Invoke-Run incremental incremental-b
Invoke-Run local local-b
Invoke-Run global global-b
Invoke-Run global global-c
Invoke-Run incremental incremental-c
Invoke-Run local local-c
Invoke-Run incremental verify-all @('--validate')
& $python -B (Join-Path $PSScriptRoot 'summarize_incremental.py')
if ($LASTEXITCODE -ne 0) { throw 'Summary failed' }
