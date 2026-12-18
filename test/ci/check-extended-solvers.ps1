# Structured C3D8 traction test: exact affine displacement, nu=0.3.
# Also compare the first 10 frequencies of the upstream beam8f example.
param(
    [Parameter(Mandatory=$true)][string]$Executable,
    [Parameter(Mandatory=$true)][string]$OutputDirectory,
    [Parameter(Mandatory=$true)][ValidateSet('SPOOLES','PASTIX','PARDISO')][string[]]$Solvers,
    [int[]]$ThreadCounts = @(1,4),
    [switch]$SkipModal,
    [switch]$RequireSpoolesMT
)
$ErrorActionPreference = 'Stop'
$PSNativeCommandUseErrorActionPreference = $false
$exe = (Resolve-Path -LiteralPath $Executable).Path
$out = [IO.Path]::GetFullPath($OutputDirectory)
New-Item -ItemType Directory -Force -Path $out | Out-Null
$culture = [Globalization.CultureInfo]::InvariantCulture
$n = 10
$side = $n + 1
$number = '[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?'
function Fmt([double]$v) { $v.ToString('G17',$culture) }
function Node([int]$i,[int]$j,[int]$k) { 1 + $i + $side * ($j + $side * $k) }
function Num([string]$s) {
    $v = [double]::Parse(($s -replace '[dD]','E'),$culture)
    if (-not [double]::IsFinite($v)) { throw "Non-finite value: $s" }
    $v
}
$lines = [Collections.Generic.List[string]]::new()
$lines.Add('*HEADING')
$lines.Add('CI: 1000 C3D8 elements, uniaxial traction with Poisson contraction')
$lines.Add('*NODE, NSET=ALLN')
$expected = @{}
for ($k=0;$k -le $n;$k++) {
    for ($j=0;$j -le $n;$j++) {
        for ($i=0;$i -le $n;$i++) {
            $id = Node $i $j $k
            $x=$i/$n; $y=$j/$n; $z=$k/$n
            $lines.Add("$id, $(Fmt $x), $(Fmt $y), $(Fmt $z)")
            $expected[$id] = @(0.1*$x; -0.03*$y; -0.03*$z)
        }
    }
}
$lines.Add('*ELEMENT, TYPE=C3D8, ELSET=SOLID')
$el=0
for ($k=0;$k -lt $n;$k++) {
    for ($j=0;$j -lt $n;$j++) {
        for ($i=0;$i -lt $n;$i++) {
            $el++
            $ids=@((Node $i $j $k);(Node ($i+1) $j $k);(Node ($i+1) ($j+1) $k);(Node $i ($j+1) $k);(Node $i $j ($k+1));(Node ($i+1) $j ($k+1));(Node ($i+1) ($j+1) ($k+1));(Node $i ($j+1) ($k+1)))
            $lines.Add("$el, $($ids -join ', ')")
        }
    }
}
foreach ($s in @('*MATERIAL, NAME=ELASTIC','*ELASTIC','1000., 0.3','*SOLID SECTION, ELSET=SOLID, MATERIAL=ELASTIC','*BOUNDARY')) { $lines.Add($s) }
# Only normal displacement constrained on the three symmetry planes.
for ($k=0;$k -le $n;$k++) {
    for ($j=0;$j -le $n;$j++) { $lines.Add("$(Node 0 $j $k), 1, 1, 0.") }
    for ($i=0;$i -le $n;$i++) { $lines.Add("$(Node $i 0 $k), 2, 2, 0.") }
}
for ($j=0;$j -le $n;$j++) { for ($i=0;$i -le $n;$i++) { $lines.Add("$(Node $i $j 0), 3, 3, 0.") } }
foreach ($s in @('*STEP','*STATIC, SOLVER=@SOLVER@','1., 1.','*CLOAD')) { $lines.Add($s) }
# Consistent nodal forces for unit face, traction=100: total force exactly 100.
for ($k=0;$k -le $n;$k++) {
    for ($j=0;$j -le $n;$j++) {
        $wy=if ($j -eq 0 -or $j -eq $n) {0.5} else {1.0}
        $wz=if ($k -eq 0 -or $k -eq $n) {0.5} else {1.0}
        $lines.Add("$(Node $n $j $k), 1, $(Fmt (100*$wy*$wz/($n*$n)))")
    }
}
foreach ($s in @('*NODE PRINT, NSET=ALLN','U','*END STEP')) { $lines.Add($s) }
$template = $lines -join "`n"
$env:OPENBLAS_NUM_THREADS = '1'
$env:PASTIX_SCHEDULER = '0'
$env:PASTIX_ORDERING = '0'
$env:MKL_NUM_THREADS = '1' # supported sequential runtime; TBB ignores this
function RunCase([string]$dir,[string]$job,[string]$inputText) {
    New-Item -ItemType Directory -Force -Path $dir | Out-Null
    Push-Location $dir
    try {
        foreach ($ext in @('dat','frd','sta','cvg','log','eig')) {
            Remove-Item -LiteralPath "$job.$ext" -Force -ErrorAction SilentlyContinue
        }
        $inputText | Set-Content -LiteralPath "$job.inp" -Encoding ascii
        $log = & $exe -i $job 2>&1 | Out-String
        $code = $LASTEXITCODE
        $log | Set-Content -LiteralPath "$job.log"
        if ($code -ne 0 -or $log -match '(?im)\*ERROR|fatal error|could not converge|Solution contains NaN' -or $log -notmatch 'Total CalculiX Time:') {
            Get-Content -LiteralPath "$job.log" -Tail 80 | Write-Host
            throw "$job failed (exit $code)"
        }
        @{Data=(Get-Content -Raw -LiteralPath "$job.dat");Log=$log}
    } finally { Pop-Location }
}
function AssertSolver([string]$solver,[string]$log) {
    $marker = switch ($solver) {
        SPOOLES { 'Factoring the system of equations using the (?:un)?symmetric spooles solver' }
        PARDISO { 'Factoring the system of equations using the (?:un)?symmetric pardiso solver' }
        PASTIX { 'IPARM_MIXED=\d+' }
    }
    if ($log -notmatch $marker) {
        Write-Host $log
        throw "$solver not confirmed in output"
    }
}
$reference = $null
foreach ($threads in $ThreadCounts) {
    if ($threads -lt 1) { throw 'Thread count must be positive' }
    $env:OMP_NUM_THREADS = "$threads"
    $env:CCX_NPROC_EQUATION_SOLVER = "$threads"
    foreach ($solver in $Solvers) {
        $job = "$($solver.ToLowerInvariant())-$threads"
        $r = RunCase (Join-Path $out $job) $job ($template.Replace('@SOLVER@',$solver))
        AssertSolver $solver $r.Log
        if ($RequireSpoolesMT -and $solver -eq 'SPOOLES') {
            $reported=[regex]::Match($r.Log,'Using up to (\d+) cpu\(s\) for spooles')
            if (-not $reported.Success -or ($threads -gt 1 -and [int]$reported.Groups[1].Value -lt 2)) {
                throw "SPOOLES MT branch not confirmed for $job"
            }
            Write-Host "SPOOLES reported CPU limit: $($reported.Groups[1].Value); requested $threads"
        }
        if ($r.Data -notmatch '(?im)^\s*displacements .* for set ALLN\s+and time') { throw "$job missing displacement output" }
        $rows = [regex]::Matches($r.Data,"(?m)^\s*(\d+)[ \t]+($number)[ \t]+($number)[ \t]+($number)[ \t]*\r?$")
        $seen = @{}
        $maxErr=0.0; $maxDelta=0.0
        foreach ($row in $rows) {
            $id=[int]$row.Groups[1].Value
            if (-not $expected.ContainsKey($id) -or $seen.ContainsKey($id)) { throw "$job unexpected node $id" }
            $u=@(2..4 | ForEach-Object { Num $row.Groups[$_].Value })
            $seen[$id]=$u
            for ($d=0;$d -lt 3;$d++) {
                $maxErr=[Math]::Max($maxErr,[Math]::Abs($u[$d]-$expected[$id][$d]))
                if ($null -ne $reference) { $maxDelta=[Math]::Max($maxDelta,[Math]::Abs($u[$d]-$reference[$id][$d])) }
            }
        }
        if ($seen.Count -ne $expected.Count -or $maxErr -gt 1e-6 -or $maxDelta -gt 1e-6) {
            throw "${job}: missing nodes or excessive error: nodes=$($seen.Count) analytical=$maxErr comparison=$maxDelta"
        }
        if ($null -eq $reference) { $reference=$seen }
        Write-Host "PASS: $job; 1000 elements, $($seen.Count) nodes, max analytical error $maxErr, max cross-run difference $maxDelta; requested CCX threads $threads"
    }
}
if (-not $SkipModal) {
    # Use upstream reference eigenfrequencies, not exact eigenvectors (sign and basis can vary).
    $upstream=Join-Path $PSScriptRoot '..'
    $beam=Get-Content -Raw -LiteralPath (Join-Path $upstream 'beam8f.inp')
    function Frequencies([string]$dat) {
        $section=($dat -split 'P A R T I C I P A T I O N')[0]
        if ($section -notmatch 'E I G E N V A L U E') { throw 'Missing eigenvalue output' }
        $m=[regex]::Matches($section,"(?m)^\s*(\d+)[ \t]+($number)[ \t]+($number)[ \t]+($number)[ \t]+($number)[ \t]*\r?$")
        if ($m.Count -ne 10) { throw "Expected 10 eigenfrequencies, found $($m.Count)" }
        for ($a=0;$a -lt 10;$a++) {
            if ([int]$m[$a].Groups[1].Value -ne ($a+1)) { throw 'Unexpected mode numbering' }
            Num $m[$a].Groups[4].Value
        }
    }
    $ref=@(Frequencies (Get-Content -Raw -LiteralPath (Join-Path $upstream 'beam8f.dat.ref')))
    foreach ($solver in $Solvers) {
        # In upstream arpack.c, SOLVER=PASTIX delegates to PARDISO when
        # both are compiled in. Keep the requested input and validate the
        # actual backend; do not claim independent PaStiX modal coverage.
        $backend=$solver
        if ($solver -eq 'PASTIX' -and $Solvers -contains 'PARDISO') {
            $backend='PARDISO'
            Write-Host 'Modal SOLVER=PASTIX intentionally delegates to PARDISO in this combined build'
        }
        $job="modal-$($solver.ToLowerInvariant())"
        $inputText=$beam -replace '(?im)^\*FREQUENCY[ \t]*\r?$',"*FREQUENCY, SOLVER=$solver"
        if ($inputText -eq $beam) { throw 'Unable to select modal solver' }
        $r=RunCase (Join-Path $out $job) $job $inputText
        AssertSolver $backend $r.Log
        $freq=@(Frequencies $r.Data)
        $maxRel=0.0
        for ($a=0;$a -lt 10;$a++) {
            if ($freq[$a] -le 0 -or $ref[$a] -le 0) { throw "$job nonpositive frequency" }
            $maxRel=[Math]::Max($maxRel,[Math]::Abs($freq[$a]-$ref[$a])/$ref[$a])
        }
        if ($maxRel -gt 1e-3) { throw "$job eigenfrequency relative error $maxRel" }
        Write-Host "PASS: $job (actual backend $backend); 10 upstream beam8f eigenfrequencies, max relative error $maxRel"
    }
}
exit 0
