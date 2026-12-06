# Run the same linear elastic C3D8 patch test with selected linked solvers.
# Unit cube, E = 1000, nu = 0, F = 4 x 25: Ux = 0.1, Uy = Uz = 0.
param(
    [Parameter(Mandatory = $true)][string]$Executable,
    [Parameter(Mandatory = $true)][string]$OutputDirectory,
    [ValidateSet('SPOOLES','PASTIX','PARDISO')][string[]]$Solvers = @('SPOOLES','PASTIX'),
    [ValidateSet(-1,0,1)][int]$ExpectedPastixMixed = -1
)
$ErrorActionPreference = 'Stop'
$PSNativeCommandUseErrorActionPreference = $false
$exe = (Resolve-Path -LiteralPath $Executable).Path
$template = Get-Content -Raw -LiteralPath (Join-Path $PSScriptRoot 'unit-cube.inp.in')
$output = [System.IO.Path]::GetFullPath($OutputDirectory)
New-Item -ItemType Directory -Force -Path $output | Out-Null
$env:OMP_NUM_THREADS = '2'
$env:CCX_NPROC_EQUATION_SOLVER = '2'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '2'
$env:PASTIX_SCHEDULER = '0'
$env:PASTIX_ORDERING = '0'
$culture = [System.Globalization.CultureInfo]::InvariantCulture
$number = '[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?'
$tolerance = 1.0e-6
$failures = @()

foreach ($solver in $Solvers) {
    $env:MKL_NUM_THREADS = if ($solver -eq 'PARDISO') { '1' } else { '2' }
    $job = $solver.ToLowerInvariant()
    $dir = Join-Path $output $job
    New-Item -ItemType Directory -Force -Path $dir | Out-Null
    Push-Location $dir
    try {
        # A previous run must never supply the result of a failed analysis.
        foreach ($extension in @('dat','frd','sta','cvg','log')) {
            Remove-Item -LiteralPath "$job.$extension" -Force -ErrorAction SilentlyContinue
        }
        $template.Replace('@SOLVER@', $solver) | Set-Content -LiteralPath "$job.inp" -Encoding ascii
        $log = & $exe -i $job 2>&1 | Out-String
        $code = $LASTEXITCODE
        $log | Set-Content -LiteralPath "$job.log"
        Write-Host "$solver analysis exit code: $code"
        if ($code -ne 0 -or $log -match '(?im)\*ERROR|fatal error|could not converge|Solution contains NaN' -or
            $log -notmatch 'Total CalculiX Time:') {
            throw "$solver failed to complete the analysis"
        }
        $marker = if ($solver -eq 'SPOOLES') {
            'Factoring the system of equations using the (?:un)?symmetric spooles solver'
        } elseif ($solver -eq 'PARDISO') {
            'Factoring the system of equations using the (?:un)?symmetric pardiso solver'
        } else {
            'IPARM_MIXED=\d+'
        }
        if ($log -notmatch $marker) {
            throw "$solver was not confirmed in the solver output"
        }
        if ($solver -eq 'PASTIX' -and $ExpectedPastixMixed -ge 0) {
            $modes = @([regex]::Matches($log, 'IPARM_MIXED=(\d+)') | ForEach-Object {
                [int]$_.Groups[1].Value
            })
            if ($modes.Count -eq 0 -or $modes[0] -ne $ExpectedPastixMixed -or
                ($ExpectedPastixMixed -eq 0 -and ($modes -contains 1))) {
                throw "Unexpected PaStiX precision modes: $($modes -join ', ')"
            }
            Write-Host "PASS: PaStiX precision modes $($modes -join ', ')"
        }
        $dat = Get-Content -Raw -LiteralPath "$job.dat"
        if ($dat -notmatch '(?im)^\s*displacements .* for set LOADED\s+and time') {
            throw "${solver}: expected displacement output for LOADED"
        }
        $rows = [regex]::Matches($dat, "(?m)^\s*(\d+)[ \t]+($number)[ \t]+($number)[ \t]+($number)[ \t]*\r?$")
        $seen = @{}
        foreach ($row in $rows) {
            $node = [int]$row.Groups[1].Value
            if ($node -notin @(2,3,6,7) -or $seen.ContainsKey($node)) {
                throw "Unexpected or duplicate displacement row for node $node"
            }
            $seen[$node] = $true
            $u = @(2..4 | ForEach-Object {
                [double]::Parse(($row.Groups[$_].Value -replace '[dD]','E'), $culture)
            })
            if ([Math]::Abs($u[0] - 0.1) -gt $tolerance -or
                [Math]::Abs($u[1]) -gt $tolerance -or
                [Math]::Abs($u[2]) -gt $tolerance) {
                throw "$solver node ${node}: displacement outside tolerance ($($u -join ', '))"
            }
            Write-Host "$solver node ${node}: U = ($($u -join ', '))"
        }
        if ($seen.Count -ne 4) {
            throw "${solver}: expected four loaded-node displacement rows, found $($seen.Count)"
        }
        Write-Host "PASS: $solver, analytical displacement tolerance $tolerance"
    } catch {
        $failures += "$solver : $($_.Exception.Message)"
        Write-Warning $_.Exception.Message
        if (Test-Path -LiteralPath "$job.log") {
            Get-Content -LiteralPath "$job.log" -Tail 100 | Write-Host
        }
    } finally {
        Pop-Location
    }
}
if ($failures.Count -gt 0) {
    throw ($failures -join '; ')
}
