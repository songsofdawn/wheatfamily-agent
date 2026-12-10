$ErrorActionPreference = 'Stop'
$toolDirectory = Join-Path $PSScriptRoot 'tools'
$release = Get-Content -Raw -Encoding utf8 (Join-Path $toolDirectory 'paml_release.json') | ConvertFrom-Json
$archive = Join-Path $toolDirectory $release.asset
if (-not (Test-Path -LiteralPath $archive)) {
    Invoke-WebRequest -Uri $release.url -OutFile $archive
}
$digest = (Get-FileHash -Algorithm SHA256 -LiteralPath $archive).Hash.ToLowerInvariant()
if ("sha256:$digest" -ne $release.published_digest) {
    throw 'PAML 官方归档 SHA-256 不符'
}
tar -xzf $archive -C $toolDirectory
if ($LASTEXITCODE -ne 0) {
    throw 'PAML 官方归档解压失败'
}
