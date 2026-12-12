# 从仓库根目录运行，原始分析目录只读。仅在明确需要重建组版时调用。
param([string]$Runtime="$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies",
      [string]$SheetTools="$HOME/.codex/plugins/cache/openai-primary-runtime/spreadsheets/26.1130.10127/skills/spreadsheets/container_tools")
$ErrorActionPreference='Stop'
$PSNativeCommandUseErrorActionPreference=$true
$b=$Runtime
$x=$SheetTools
$p="$b/python/python.exe"
$v='.venv/phase02/Scripts/python.exe'
$l='projects/SDR/phase05e/layout'
$s="$l/scripts"
if ((Resolve-Path $s).Path -ne $PSScriptRoot) {throw '请从仓库根目录运行'}
Remove-Item -LiteralPath Env:SDR_BOUNDS -ErrorAction SilentlyContinue
& $v -B -X utf8 "$s/figures.py"
$env:SDR_BOUNDS='1'
try {
    & $v -B -X utf8 "$s/figures.py" | Set-Content -Encoding utf8NoBOM -LiteralPath "$l/qa/bounds.txt"
} finally {Remove-Item -LiteralPath Env:SDR_BOUNDS}
& $p -B -X utf8 "$s/review.py"
& "$s/export.ps1"
& $p -B -X utf8 "$s/package_data.py"
# Windows 没有 POSIX fchmod。跳过工具内临时文件的模式复制，仍使用本机原有 ACL。
& "$b/node/bin/node.exe" "$s/workbook.mjs"
$file="$l/supplement/Tables_S1-S9.xlsx"
$scopes=@();$roles=@()
1..9 | ForEach-Object {$j=$_;$c='HGFHHHHHI'[$j-1];$scopes+=@('--title',"S$j!B2:$($c)2",'--gutter',"S$j!A");$roles+=@('--print-support',"S$j")}
& $p -X utf8 -B -c "import os,sys,runpy;os.fchmod=getattr(os,'fchmod',lambda fd,mode:None);sys.argv=sys.argv[1:];runpy.run_path(sys.argv[0],run_name='__main__')" "$x/set_default_font.py" $file --middle @roles
& $p -X utf8 -B "$x/check_style.py" $file --middle @roles @scopes
& $p -X utf8 -B "$x/check_formulas.py" $file
if (Test-Path -LiteralPath "$file.inspect.ndjson") {Remove-Item -LiteralPath "$file.inspect.ndjson"}
& $p -B -X utf8 -W ignore "$s/render.py"
if (Test-Path -LiteralPath "$l/qa/mpl/fontlist-v3.11.0.json") {Remove-Item -LiteralPath "$l/qa/mpl/fontlist-v3.11.0.json"}
& $p -B -X utf8 -W ignore "$s/audit.py" --seal

