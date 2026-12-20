param([string]$Algorithm = 'test', [string]$CaseFile)
$ErrorActionPreference = 'Stop'
Push-Location $PSScriptRoot
try {
    New-Item -ItemType Directory -Force build | Out-Null
    $compiler = if ($env:CXX) { $env:CXX } else { 'g++' }
    $flags = @('-std=c++17', '-Wall', '-Wextra', '-Wpedantic', '-Iinclude')
    & $compiler @flags examples/graph_cli.cpp -o build/graph_cli.exe
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    if ($Algorithm -eq 'test') {
        & $compiler @flags tests/test.cpp -o build/tests.exe
        if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
        & ./build/tests.exe
        if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
        function Test-GraphCase($Name, $Fixture, $Expected) {
            $lines = Get-Content -LiteralPath "cases/$Fixture.txt" | & ./build/graph_cli.exe $Name
            if ($LASTEXITCODE -ne 0 -or $lines -cnotcontains $Expected) {
                throw "Failed $Name with output $lines"
            }
            Write-Output "PASS $Name $Expected"
        }
        Test-GraphCase prim undirected 'cost 7'
        Test-GraphCase hk bipartite 'size 3'
        Test-GraphCase postman postman 'cost 18'
        Test-GraphCase dinic flow 'value 5'
        Test-GraphCase bellman-ford negative 'dist 0 2 -2 1 INF'
        Test-GraphCase dmp k33 'NO'
    } elseif ($Algorithm -ne 'build') {
        if (!$CaseFile) { throw 'Provide an input file' }
        Get-Content -LiteralPath $CaseFile | & ./build/graph_cli.exe $Algorithm
        if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    }
} finally {
    Pop-Location
}
