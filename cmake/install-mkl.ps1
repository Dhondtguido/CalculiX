$ErrorActionPreference = 'Stop'
$prefix = Join-Path $PWD 'deps/mkl'
if ($env:CCX_MKL_VERSION -notmatch '^\d+(\.\d+)+$') { throw 'Missing or invalid resolved stable oneMKL version' }
$version = $env:CCX_MKL_VERSION
python -m pip install --index-url https://pypi.org/simple --only-binary=:all: --ignore-installed --prefix "$prefix" --report mkl-install-report.json --require-hashes -r mkl-requirements.lock
if ($LASTEXITCODE -ne 0) { throw 'oneMKL installation failed' }
$report = Get-Content mkl-install-report.json -Raw | ConvertFrom-Json
foreach ($name in @('mkl', 'mkl-devel', 'mkl-include')) {
  $matches = @($report.install | Where-Object { ($_.metadata.name -replace '_','-') -eq $name })
  if ($matches.Count -ne 1 -or $matches[0].metadata.version -ne $version) { throw "Unexpected installed version of $name" }
}
$report.install | ForEach-Object { "$($_.metadata.name)==$($_.metadata.version)" } | Sort-Object | Set-Content -Encoding utf8 mkl-packages.txt
Get-Content mkl-packages.txt
$headers = @(Get-ChildItem -LiteralPath $prefix -Recurse -File -Filter mkl_service.h)
$imports = @(Get-ChildItem -LiteralPath $prefix -Recurse -File -Filter mkl_rt.lib)
$runtime = @(Get-ChildItem -LiteralPath $prefix -Recurse -File | Where-Object Name -Match '^mkl_rt(?:[.]\d+)?[.]dll$')
if ($headers.Count -ne 1 -or $imports.Count -ne 1 -or $runtime.Count -lt 1) {
  throw 'Cannot locate unique oneMKL headers, import library and runtime DLL'
}
$dllDirs = @(Get-ChildItem -LiteralPath $prefix -Recurse -File -Filter '*.dll' | ForEach-Object DirectoryName | Sort-Object -Unique)
"CCX_MKL_INCLUDE=$($headers[0].DirectoryName.Replace('\','/'))" >> $env:GITHUB_ENV
"CCX_MKL_IMPORT=$($imports[0].FullName.Replace('\','/'))" >> $env:GITHUB_ENV
"CCX_MKL_DLL_DIRS=$($dllDirs -join ';')" >> $env:GITHUB_ENV
Write-Host "MKL import library: $($imports[0].FullName)"
Write-Host "MKL runtime: $($runtime.FullName -join ', ')"
"oneMKL version: $version" | Set-Content -Encoding utf8 mkl-runtime.txt
$runtime | ForEach-Object Name | Add-Content -Encoding utf8 mkl-runtime.txt
