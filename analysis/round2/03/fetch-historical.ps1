param([Parameter(Mandatory=$true)][string]$Stage)
$ErrorActionPreference='Stop'
# Bulk public products; no local identifiers are transmitted.
$base='https://sdss.physics.nyu.edu/vagc-dr7/vagc2/'
$items=@(
    @('object_sdss_spectro.fits','object_sdss_spectro.fits',2597016960,'5b53f41093b0b79baf6eb1779b4b50cb72e256bb8be4f5e8656b41fc19a348eb'),
    @('collisions.nearest.fits','collisions/collisions.nearest.fits',115320960,'84d65d671f5776830c5367f50e83ec09186d317c18b5a68d4bce4e59d5d67ab7')
)
foreach($item in $items){
    $target=Join-Path $Stage $item[0]
    if(-not(Test-Path -LiteralPath $target)){
        Invoke-WebRequest -Uri ($base+$item[1]) -OutFile $target -TimeoutSec 600
    }
    if((Get-Item -LiteralPath $target).Length -ne $item[2]){throw 'Incomplete historical file'}
    if((Get-FileHash -LiteralPath $target -Algorithm SHA256).Hash.ToLowerInvariant() -ne $item[3]){
        throw 'Historical bytes changed; inspect version before reuse'
    }
    Write-Output "$($item[0]) verified"
}
