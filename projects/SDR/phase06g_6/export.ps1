$ErrorActionPreference='Stop'
$word=New-Object -ComObject Word.Application
try {
 $word.Visible=$false
 $word.DisplayAlerts=0
 foreach($name in @('Manuscript_Submission','Title_Page','Cover_Letter','Highlights')){
  $d=$word.Documents.Open("$PSScriptRoot\$name.docx",$false,$true,$false)
  try {
   $d.Repaginate()
   $d.ExportAsFixedFormat("$PSScriptRoot\$name.pdf",17,$false,0,0,1,1,0,$true,$true,1,$true,$true,$true)
   Write-Output "$name Word $($word.Version) / $($d.ComputeStatistics(2))"
  } finally {$d.Close(0)}
 }
} finally {$word.Quit()}
