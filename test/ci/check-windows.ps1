# Run the same solver checks on original and staged Windows binaries.
param(
    [Parameter(Mandatory=$true)]
    [ValidateSet('ucrt64-lp64','ucrt64-static-lp64','ucrt64-pardiso-lp64','ucrt64-static-ilp64','ucrt64-pardiso-ilp64')]
    [string]$Preset,
    [switch]$Release,
    [switch]$ExperimentalTbb
)
$ErrorActionPreference = 'Stop'
$PSNativeCommandUseErrorActionPreference = $false
$ilp64 = $Preset -like '*-ilp64'
$dynamic = $Preset -eq 'ucrt64-lp64'
$mixed = $Preset -like 'ucrt64-pardiso-*'
if ($ExperimentalTbb -and (-not $Release -or -not $mixed)) {
    throw 'TBB experiment requires a staged PARDISO executable'
}
$env:PATH = "$env:SystemRoot\System32;$env:SystemRoot"
[string[]]$solvers = if ($ilp64) { 'PASTIX' } elseif ($dynamic) { 'SPOOLES' } else { 'SPOOLES', 'PASTIX' }
if ($dynamic) {
    if (-not (Test-Path -LiteralPath $env:CCX_UCRT_BIN)) { throw 'Cannot locate UCRT64 runtime directory' }
    $env:PATH = "$env:CCX_UCRT_BIN;$env:PATH"
}
if ($mixed) {
    $env:PATH += ";$env:CCX_MKL_DLL_DIRS"
    $env:MKL_INTERFACE_LAYER = if ($ilp64) { 'ILP64' } else { 'LP64' }
    $env:MKL_THREADING_LAYER = if ($ExperimentalTbb) { 'TBB' } else { 'SEQUENTIAL' }
    $solvers += 'PARDISO'
}
$exe = if ($Release) { 'release/stage/CalculiX.exe' } else { "build/$Preset/CalculiX.exe" }
$output = if ($Release) { 'build/release-solver-tests' } else { 'build/solver-tests' }
if ($ExperimentalTbb) {
    $output = 'build/tbb-solver-tests'
    $solvers = @('PARDISO')
    $dlls = @($env:CCX_MKL_DLL_DIRS -split ';' | ForEach-Object { Get-ChildItem -LiteralPath $_ -File -Filter '*.dll' })
    if (-not ($dlls.Name -match '^mkl_tbb_thread(?:[.]\d+)?[.]dll$') -or -not ($dlls.Name -match '^tbb12(?:[.]\d+)?[.]dll$')) {
        throw 'Experimental TBB runtime DLLs are missing'
    }
    Write-Host "Experimental MKL_THREADING_LAYER=TBB, interface=$env:MKL_INTERFACE_LAYER; no controlled thread count or performance claim"
}
if ($Release) {
    $exe = (Resolve-Path -LiteralPath $exe).Path
    $version = & $exe -v 2>&1 | Out-String
    if ($LASTEXITCODE -ne 201 -or $version -notmatch 'This is Version') {
        throw 'Stripped executable failed the version smoke test'
    }
}
$expectedMixed = if ($ilp64) { 0 } elseif ($dynamic) { -1 } else { 1 }
& "$PSScriptRoot/check-static-solvers.ps1" -Executable $exe -OutputDirectory $output -Solvers $solvers -ExpectedPastixMixed $expectedMixed
if ($Release) {
    # Keep TBB smoke/mesh coverage separate; no claim about actual TBB worker counts.
    & "$PSScriptRoot/check-extended-solvers.ps1" -Executable $exe -OutputDirectory (Join-Path $output 'extended') -Solvers $solvers -SkipModal:$ExperimentalTbb
}
exit 0
