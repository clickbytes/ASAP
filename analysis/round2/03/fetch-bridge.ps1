param([Parameter(Mandatory=$true)][string]$Stage)
$ErrorActionPreference='Stop'
# Public server-side selection only. No local identifiers enter any request.
$base="FROM PhotoPrimaryDR7 p JOIN SpecObjAll s ON s.bestObjID=p.dr8ObjID WHERE s.class='GALAXY' AND s.sciencePrimary=1 AND "
$queries=@(
    "SELECT p.dr7objID,p.dr8objID,p.distance $base s.z>0.02 AND s.z<0.10",
    "SELECT p.dr7objID,p.dr8objID,p.distance $base s.z>=0.10 AND s.z<0.22"
)
for($i=0;$i -lt $queries.Count;$i++){
    $url='https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?cmd='+[Uri]::EscapeDataString($queries[$i])+'&format=csv'
    $target=Join-Path $Stage "bridge-$i.csv"
    Invoke-WebRequest -Uri $url -OutFile $target -TimeoutSec 55
    Write-Output "Partition $i retrieved; verify counts and hashes before use."
}
