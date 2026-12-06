param([Parameter(Mandatory=$true)][string]$Preset)
$ErrorActionPreference = 'Stop'
$mixed = $Preset -like 'ucrt64-pardiso-*'
$ilp64 = $Preset -like '*-ilp64'
$mklImports = 0
$dlls = @(Get-Content dll-imports.txt | ForEach-Object {
  if ($_ -match 'DLL Name:\s*(\S+)') { $Matches[1] }
})
if ($dlls.Count -eq 0) { throw 'No PE imports found' }
foreach ($dll in $dlls) {
  if ($mixed -and $dll -match '^mkl_rt(?:[.]\d+)?[.]dll$') {
    $mklImports++
    continue
  }
  if ($dll -match '^(api-ms-win-|ext-ms-win-)') { continue }
  if ($dll -match '^(lib|msys-|cyg|mkl|iomp|vcomp)') {
    throw "Non-system runtime/solver DLL: $dll"
  }
  if (-not (Test-Path -LiteralPath (Join-Path "$env:SystemRoot\System32" $dll))) {
    throw "Non-system DLL: $dll"
  }
}
if ($mixed -and $mklImports -ne 1) {
  throw 'Mixed executable must directly import exactly one mkl_rt DLL'
}
$env:PATH = "$env:SystemRoot\System32;$env:SystemRoot"
if ($mixed) {
  $env:PATH += ";$env:CCX_MKL_DLL_DIRS"
  $env:MKL_INTERFACE_LAYER = if ($ilp64) { 'ILP64' } else { 'LP64' }
  $env:MKL_THREADING_LAYER = 'SEQUENTIAL'
}
$exe = (Resolve-Path "build/$Preset/CalculiX.exe").Path
# CalculiX -v calls stop(), which uses exit(201) in src/stop.f.
# Capture the native exit status explicitly; do not treat it as a PowerShell error.
$PSNativeCommandUseErrorActionPreference = $false
$version = & $exe -v 2>&1 | Out-String
$versionExit = $LASTEXITCODE
$version
Write-Host "Version command exit code: $versionExit"
if ($versionExit -ne 201 -or $version -notmatch 'This is Version') {
  throw 'Static executable failed the version smoke test'
}
# The GitHub Actions pwsh wrapper propagates LASTEXITCODE by default.
# Only after verifying the exact expected exit status, return success.
exit 0
