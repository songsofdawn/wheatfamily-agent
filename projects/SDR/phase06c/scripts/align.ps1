param([string]$Group="main")
$ErrorActionPreference="Stop"
Add-Type -Path "$PSScriptRoot/Splice.cs"
$folder=Split-Path $PSScriptRoot
$results=foreach($r in Import-Csv "$folder/cache/queries.tsv" -Delimiter "`t"){
 if($r.group -eq $Group){
  $r.gene+"`t"+$r.strand+"`t"+[Splice]::Local($r.window,$r.query)
 }
}
@("gene`tstrand`tscore`tq0`tq1`ts0`ts1`tins`tdel`tintrons")+$results | Set-Content -Encoding utf8 "$folder/data/$Group.tsv"
