$ErrorActionPreference = 'Stop'
$package = (Resolve-Path 'dist/SpinSpecDesktop-1.0-rc1-win64').Path
$fixture = (Resolve-Path 'desktop/testdata/HP_earth.set').Path
$work = Join-Path $env:RUNNER_TEMP 'SpinSpec portable smoke'
New-Item -ItemType Directory -Path $work -ErrorAction Stop | Out-Null
Copy-Item $fixture (Join-Path $work 'model.set')
# Exclude developer tools and QT_PLUGIN_PATH from the runtime environment.
$env:PATH = "$env:SystemRoot\System32;$env:SystemRoot"
Remove-Item Env:QT_PLUGIN_PATH -ErrorAction SilentlyContinue
Remove-Item Env:QT_QPA_PLATFORM_PLUGIN_PATH -ErrorAction SilentlyContinue
$env:OPENBLAS_NUM_THREADS = '1'
Push-Location $work
try {
    & (Join-Path $package 'spinspec.exe') model.set spectrum.ssp --binary
    if ($LASTEXITCODE -ne 0 -or !(Test-Path spectrum.ssp)) {
        throw "Portable engine failed: $LASTEXITCODE"
    }
    & (Join-Path $package 'ssp_read_window.exe') spectrum.ssp --window 0 3000 0.01 0.5 spectrum.csv
    if ($LASTEXITCODE -ne 0 -or !(Test-Path spectrum.csv)) {
        throw "Portable renderer failed: $LASTEXITCODE"
    }
    if ((Get-Item spectrum.csv).Length -le 100) { throw 'Empty spectrum CSV' }

    $gui = Start-Process -FilePath (Join-Path $package 'SpinSpecDesktop.exe') -WorkingDirectory $work -PassThru
    try {
        Start-Sleep -Seconds 7
        $gui.Refresh()
        if ($gui.HasExited) { throw "GUI exited: $($gui.ExitCode)" }
        if (!$gui.MainWindowHandle) { throw 'GUI did not create a main window' }
        Write-Host "GUI opened: $($gui.MainWindowTitle)"
    } finally {
        if (!$gui.HasExited) { Stop-Process -Id $gui.Id -Force }
    }
    Write-Host 'Portable engine, renderer and GUI startup passed with a system-only PATH.'
} finally {
    Pop-Location
}
