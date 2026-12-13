$ErrorActionPreference='Stop'
$folder=(Resolve-Path "$PSScriptRoot/../manuscript").Path
$word=New-Object -ComObject Word.Application
try {
    $word.Visible=$false
    $word.DisplayAlerts=0
    $doc=$word.Documents.Open("$folder\manuscript.docx",$false,$true,$false)
    try {
        $doc.Repaginate()
        $doc.ExportAsFixedFormat("$folder\manuscript.pdf",17,$false,0,0,1,1,0,$true,$true,1,$true,$true,$true)
        Write-Output "Word $($word.Version) / $($doc.ComputeStatistics(2))"
    } finally {$doc.Close(0)}
} finally {$word.Quit()}
