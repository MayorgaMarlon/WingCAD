$ErrorActionPreference = 'Stop'
$projectRoot = Split-Path -Parent $PSScriptRoot
$compiler = Join-Path $env:WINDIR 'Microsoft.NET\Framework64\v4.0.30319\csc.exe'
$source = Join-Path $PSScriptRoot 'WingCADLauncher.cs'
$target = Join-Path $projectRoot 'WingCAD.exe'
& $compiler /nologo /target:winexe /reference:System.Windows.Forms.dll "/out:$target" $source
if ($LASTEXITCODE -ne 0) { throw 'Launcher compilation failed.' }
Copy-Item -LiteralPath $target -Destination (Join-Path $projectRoot 'WingCAD Simulation.exe') -Force
