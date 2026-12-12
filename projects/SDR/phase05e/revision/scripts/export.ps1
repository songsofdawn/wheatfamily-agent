$ErrorActionPreference='Stop'
$folder=(Resolve-Path "$PSScriptRoot/../manuscript").Path
$word=New-Object -ComObject Word.Application
try {
    $word.Visible=$false
    $word.DisplayAlerts=0
    $doc=$word.Documents.Open("$folder\manuscript_revised.docx",$false,$true,$false)
    try {
        $doc.Repaginate()
        $doc.ExportAsFixedFormat("$folder\manuscript_revised.pdf",17)
        Write-Output "Word $($word.Version) / $($doc.ComputeStatistics(2))"
    } finally {$doc.Close(0)}
} finally {$word.Quit()}

