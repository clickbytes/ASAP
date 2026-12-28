$ErrorActionPreference='Stop'
$urls=@(
    'https://users.flatironinstitute.org/~camels/FOF_Subfind/IllustrisTNG/L25n256/BE/BE_0/',
    'https://users.flatironinstitute.org/~camels/Sims/IllustrisTNG/L25n256/BE/BE_0/'
)
$result=foreach($url in $urls){
    $response=Invoke-WebRequest -Uri $url -TimeoutSec 15
    $links=@($response.Links.href|Where-Object {$_ -ne '../'})
    [ordered]@{url=$url;listed_links=$links.Count;offset_or_membership_named_links=@($links|Where-Object {$_ -match 'offset|member'})}
}
[ordered]@{kind='public BE0 directory-name reconnaissance';directories=@($result);
    absent_filename_is_not_global_product_absence=$true;particle_or_outcome_bytes_requested=$false}|ConvertTo-Json -Depth 6
