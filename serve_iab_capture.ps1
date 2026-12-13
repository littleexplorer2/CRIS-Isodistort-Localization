param(
    [Parameter(Mandatory)] [string] $Session,
    [string] $Python = (Join-Path $PSScriptRoot '../CRIS/.venv/Scripts/python.exe')
)

$ErrorActionPreference = 'Stop'
$stageBase = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '.capture_runs')).Path
if ($Session -match '[\\/:*?"<>|]' -or $Session -in @('.', '..') -or $Session.StartsWith('.')) {
    throw 'Invalid capture session.'
}
$sessionDir = Join-Path $stageBase $Session
$spool = [IO.Path]::GetFullPath((Join-Path $sessionDir 'iab-campaign/incoming'))
$resolvedSpool = (Resolve-Path -LiteralPath $spool).Path
if ($resolvedSpool -ne $spool -or -not $resolvedSpool.StartsWith("$stageBase\", [StringComparison]::OrdinalIgnoreCase)) {
    throw 'Start the workspace capture worker first.'
}

& $Python -B -u (Join-Path $PSScriptRoot 'iab_transport.py') --session $Session --stdout-relay |
    ForEach-Object {
        if (-not $_.StartsWith('IAB_PART ', [StringComparison]::Ordinal)) {
            $_
            return
        }
        $fields = $_ -split ' ', 4
        $leaf = $fields[1]
        $expected = $fields[2]
        if ($leaf -cnotmatch '^[0-9a-f]{32}-[0-9]{3}\.json$' -or $expected -cnotmatch '^[0-9a-f]{64}$') {
            throw 'Invalid proof part name or hash.'
        }
        $bytes = [Convert]::FromBase64String($fields[3])
        $actual = [Convert]::ToHexString([Security.Cryptography.SHA256]::HashData($bytes)).ToLowerInvariant()
        if ($actual -cne $expected) { throw 'Proof part bytes failed SHA-256 verification.' }
        $target = Join-Path $resolvedSpool $leaf
        if (Test-Path -LiteralPath $target -PathType Leaf) {
            if ((Get-FileHash -LiteralPath $target).Hash.ToLowerInvariant() -cne $actual) {
                throw 'The proof part name already has different bytes.'
            }
            return
        }
        $temp = Join-Path $resolvedSpool ('.relay-' + [Guid]::NewGuid().ToString('N') + '.tmp')
        try {
            [IO.File]::WriteAllBytes($temp, $bytes)
            [IO.File]::Move($temp, $target)
        } finally {
            if (Test-Path -LiteralPath $temp -PathType Leaf) { Remove-Item -LiteralPath $temp }
        }
    }
