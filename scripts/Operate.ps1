#requires -Version 7.3
[CmdletBinding()]
param(
 [Parameter(Mandatory)][ValidateSet('Preflight','Prepare','Observe','Freeze','Render','Verify','Activate','Start','Resume','Status','Monitor')][string]$Action,
 [Parameter(Mandatory)][string]$Workspace,
 [ValidateSet('primary','strict')][string]$Branch='primary',
 [string]$Source='C:\Users\paula\OneDrive\Documentos\Proyectos\pancancer-epigenetics',
 [string]$WitnessRoot='',[string]$Owner='',[string]$Issued='',[string]$Expires='',
 [string]$ReviewPin='',[string]$PrimaryPin='',[switch]$Beep,[ValidateRange(1,600)][int]$Interval=10
)
$ErrorActionPreference='Stop'
$PSNativeCommandArgumentPassing='Standard'
if (-not [IO.Path]::IsPathFullyQualified($Workspace) -or $Workspace -match '(?i)(^|[\\/])OneDrive[^\\/]*([\\/]|$)|(^|[\\/])\.\.([\\/]|$)|^\\\\') {throw 'Local absolute workspace required'}
$root=Join-Path $Workspace $Branch
$run=Join-Path $root 'data/interim/definitive_runs/definitive-02'
if ($Action -in 'Status','Monitor') {
    $path=Join-Path $run 'status.json'
    do {
        $file=[IO.File]::Open($path,'Open','Read',([IO.FileShare]::ReadWrite -bor [IO.FileShare]::Delete))
        try {
            $reader=[IO.StreamReader]::new($file)
            try {$s=ConvertFrom-Json -InputObject $reader.ReadToEnd()} finally {$reader.Dispose()}
        } finally {$file.Dispose()}
        if ($s.run -ne 'definitive-02' -or $s.state -notin 'running','failed','interrupted','complete'){throw 'Unknown monitor state'}
        $s | ConvertTo-Json -Depth 20
        if ($s.state -ne 'running') {
            if ($Beep) {Write-Host ([char]7) -NoNewline}
            if ($s.state -eq 'complete'){exit 0}
            exit 1
        }
        if ($Action -eq 'Status'){exit 0}
        Start-Sleep -Seconds $Interval
    } while ($true)
}
$python=Join-Path $Source '.venv/Scripts/python.exe'
$package=Split-Path -Parent (Split-Path -Parent $PSScriptRoot)
$env:PYTHONDONTWRITEBYTECODE='1'
$env:PYTHONUTF8='1'
if ($Action -in 'Preflight','Prepare') {
    & $python -I -B (Join-Path $PSScriptRoot 'local_workspace.py') $Action $package $Source $Workspace
    exit $LASTEXITCODE
}
if ($Action -in 'Verify','Activate','Start','Resume' -and $ReviewPin -cnotmatch '^[a-f0-9]{64}$'){throw 'Owner review digest required'}
if ($Branch -eq 'strict' -and $Action -notin 'Observe','Freeze' -and $PrimaryPin -cnotmatch '^[a-f0-9]{64}$'){throw 'Primary review digest required'}
if ($Action -notin 'Observe','Freeze' -and -not $WitnessRoot){throw 'Independent witness required'}
if ($Action -eq 'Render' -and (-not $Owner -or -not $Issued -or -not $Expires)){throw 'Supply actual owner and UTC dates'}
$env:LANG='C.UTF-8'
$env:LC_ALL='C.UTF-8'
$env:PYTHONPATH=Join-Path $root 'src'
foreach ($key in 'IPYTHONDIR','JUPYTER_RUNTIME_DIR','MPLCONFIGDIR','JUPYTER_CONFIG_DIR') {
    [Environment]::SetEnvironmentVariable($key,(Join-Path $root ".local/$key"),'Process')
}
# Check ancestor redirects and first-party imports before invoking the local controller.
$cursor=Get-Item -LiteralPath $root -Force
while ($null -ne $cursor) {
    if ($cursor.Attributes -band [IO.FileAttributes]::ReparsePoint) {throw 'Workspace redirect'}
    $cursor=$cursor.Parent
}
$delta=Get-Content -LiteralPath (Join-Path $package 'evidence/replay.json') -Raw | ConvertFrom-Json -AsHashtable
$sourcePins=(Get-Content -LiteralPath (Join-Path $package 'resources.json') -Raw | ConvertFrom-Json -AsHashtable).base
foreach ($key in $delta.files.Keys) {$sourcePins[$key]=$delta.files[$key].candidate}
foreach ($key in $sourcePins.Keys) {
    if ($key -match '^(src|scripts)/') {
        $file=Get-Item -LiteralPath (Join-Path $root $key)
        if (($file.Attributes -band [IO.FileAttributes]::ReparsePoint) -or (Get-FileHash -LiteralPath $file.FullName).Hash -ne $sourcePins[$key]) {throw "Changed source $key"}
    }
}
Push-Location -LiteralPath $root
try {
    & $python -B -c 'from pancancer_epigenetics.local_operations import main;main()' $Action $Workspace $Branch $WitnessRoot $Owner $Issued $Expires $ReviewPin $PrimaryPin
    exit $LASTEXITCODE
} finally {Pop-Location}

