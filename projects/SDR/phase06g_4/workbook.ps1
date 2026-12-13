$ErrorActionPreference="Stop"
$env:PYTHONUTF8="1"
$b="$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies"
$tmp=Join-Path $env:TEMP "sdr06g4"
New-Item -ItemType Directory -Force -Path $tmp|Out-Null
if (!(Test-Path "$tmp/node_modules")){New-Item -ItemType Junction -Path "$tmp/node_modules" -Target "$b/node/node_modules"|Out-Null}
Copy-Item "$PSScriptRoot/workbook.mjs" "$tmp/workbook.mjs" -Force
& "$b/node/bin/node.exe" "$tmp/workbook.mjs"
if ($LASTEXITCODE) { throw 'XLSX' }
$sk="$HOME/.codex/plugins/cache/openai-primary-runtime/spreadsheets/26.1130.10127/skills/spreadsheets/container_tools"
$f="projects/SDR/phase06g_4"
$file="$f/Supplementary_Tables.xlsx"
if(Test-Path "$file.inspect.ndjson"){Move-Item -LiteralPath "$file.inspect.ndjson" -Destination "$f/logs/inspection.ndjson" -Force}
$a=@($file,"--middle")
$c=@()
$i=0
foreach ($info in (Get-Content "$f/logs/workbook.json" -Raw -Encoding utf8|ConvertFrom-Json)){
 $i++
 $id="S$i"
 $last=[char](65+$info.header.Count)
 $a+=@("--print-output",$id)
 $c+=@("--title","$id!B2:$($last)2","--gutter","$id!A","--neutral-header","$id!B6:$($last)6")
}
& "$b/python/python.exe" -c "import runpy,sys,os;sys.argv.pop(0);sys.path.insert(0,os.path.dirname(sys.argv[0]));os.fchmod=getattr(os,'fchmod',lambda fd,mode:None);runpy.run_path(sys.argv[0],run_name='__main__')" "$sk/set_default_font.py" @a
& "$b/python/python.exe" "$sk/check_style.py" @a @c | Tee-Object "$f/logs/style.txt"
& "$b/python/python.exe" "$sk/check_formulas.py" $file 2>&1 | Tee-Object "$f/logs/formulas.txt"
