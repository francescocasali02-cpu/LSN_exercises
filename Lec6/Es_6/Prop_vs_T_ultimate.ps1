# Prop_vs_T.ps1
$inputFile = "..\INPUT\input.dat"
$seedIn    = "..\INPUT\seed.in"
$seedDir   = "seed_simul"     # cartella con seed_5 ... seed_20 (cambia il percorso se non è qui)

for ($t = 5; $t -le 20; $t += 1) {
    $val = ($t / 10).ToString([cultureinfo]::InvariantCulture)

    # trova seed_$t (con o senza estensione, es. seed_5 o seed_5.in)
    $seedSrc = Get-ChildItem -Path $seedDir -File | Where-Object { $_.BaseName -eq "seed_$t" } | Select-Object -First 1
    if (-not $seedSrc) { Write-Error "File seed_$t non trovato in $seedDir"; break }
    Copy-Item $seedSrc.FullName $seedIn -Force

    Write-Host "TEMP = $val   seed = $($seedSrc.Name)"

    (Get-Content $inputFile) -replace '^TEMP.*', "TEMP $val" | Set-Content $inputFile

    .\NSL_SIMULATOR_es6.exe

    $dir = "..\results_T_ultimate\T_$val"
    New-Item -ItemType Directory -Force -Path $dir | Out-Null
    Move-Item "..\OUTPUT\*.dat" $dir -Force
    Move-Item "..\OUTPUT\CONFIG\*.spin" $dir -Force
    Copy-Item $inputFile $dir
    Copy-Item $seedIn $dir
}