# 仅供审阅。Poppler 缩略渲染和历史图面索引，不写入历史目录。
$ErrorActionPreference='Stop'
Add-Type -AssemblyName System.Drawing
$dest='projects/SDR/phase06e/tmp/pdfs'
New-Item -ItemType Directory -Path $dest -Force | Out-Null
foreach ($phase in 'phase05e/layout','phase05e/revision','phase06c','phase06d','early') {
    $early=$phase -eq 'early'
    $files=if($early){git ls-files projects/SDR | Where-Object {$_ -match 'phase0[345].*/(figures/[^/]+|overview)\.png$' -and $_ -notmatch 'phase05e|pilot'}}else{git ls-files "projects/SDR/$phase/figures" | Where-Object {$_ -match '\.pdf$' -and $_ -notmatch '_S2.pdf'}}
    $w,$h,$cols=if($early){215,145,7}elseif($files.Count -gt 6){360,245,4}else{660,380,2}
    $sheet=[Drawing.Bitmap]::new(($w*$cols),($h*[Math]::Ceiling([double]($files.Count/$cols))))
    $g=[Drawing.Graphics]::FromImage($sheet)
    $g.Clear([Drawing.Color]::White)
    $i=0
    foreach($file in $files){
        if(!$early){pdftoppm -png -singlefile -scale-to $w $file "$dest/render";if($LASTEXITCODE){throw $file}}
        $src=if($early){$file}else{"$dest/render.png"}
        $im=[Drawing.Image]::FromFile((Resolve-Path $src))
        $ratio=[Math]::Min([double]($w/$im.Width),[double](($h-18)/$im.Height))
        $x=$w*($i%$cols)
        $y=$h*[Math]::Floor($i/$cols)
        $g.DrawImage($im,[int]$x,[int]($y+15),[int]($im.Width*$ratio),[int]($im.Height*$ratio))
        $g.DrawString([IO.Path]::GetFileNameWithoutExtension($file),[Drawing.SystemFonts]::DefaultFont,[Drawing.Brushes]::DarkBlue,$x,$y)
        $im.Dispose()
        $i++
    }
    $sheet.Save((Join-Path (Resolve-Path $dest) "$($phase.Split('/')[-1]).png"))
    $g.Dispose()
    $sheet.Dispose()
}

