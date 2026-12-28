param([Parameter(Mandatory=$true)][string]$Stage)
$ErrorActionPreference = 'Stop'
# Use build-env.ps1 first, then pass its toolchain directory as Stage.
# No raw third-party catalogue is written to the checkout or redistributed.
$root = [System.IO.Path]::GetFullPath($Stage)
if (-not (Test-Path -LiteralPath $root -PathType Container)) {
    throw 'Create the build-drive staging directory with build-env.ps1 first.'
}
$catalog = 'https://cosmo.nyu.edu/~tinker/GROUP_FINDER/SELFCAL_GROUPS/'
$nyu = 'https://sdss.physics.nyu.edu/lss/dr72/bright/34/lss/'
$sources = @(
    @('group.dat', ($catalog+'sdss_kdgroups_v1.0.dat')),
    @('lss.dat', ($nyu+'lss.dr72bright34.dat')),
    @('id.dat', ($nyu+'id.dr72bright34.dat')),
    @('sectors.dat', ($nyu+'sectors.dr72bright34.dat')),
    @('mregion.dat', ($nyu+'mregion.dr72bright34.dat')),
    @('README.dr72bright34', ($nyu+'README.dr72bright34'))
)
$expected = Get-Content -LiteralPath (Join-Path $PSScriptRoot 'metadata-audit.json') -Raw | ConvertFrom-Json
foreach ($source in $sources) {
    $name = $source[0]
    $target = Join-Path $root $name
    if (-not (Test-Path -LiteralPath $target)) {
        Invoke-WebRequest -Uri $source[1] -OutFile $target -TimeoutSec 60
    }
    $actual = (Get-FileHash -LiteralPath $target -Algorithm SHA256).Hash.ToLowerInvariant()
    if ($actual -ne $expected.external.files.$name.sha256) {
        throw "Hash mismatch for $name; do not silently adopt a changed release."
    }
    Write-Output "$name SHA256 verified"
}
