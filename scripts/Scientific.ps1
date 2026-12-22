#requires -Version 7.3
[CmdletBinding()]
param(
 [Parameter(Mandatory,Position=0)]
 [ValidateSet('Preflight','Start','Resume','Status','Monitor','Stop','Clean','Report','Correction')][string]$Action,
 [Parameter(Mandatory)][ValidatePattern('^[a-z0-9][a-z0-9_-]{0,47}$')][string]$Run,
 [string]$Owner=$env:USERNAME,[string]$Expires='',[string]$Pin='',[string]$Amendment='',
 [string]$Attempt='',[ValidateSet('CleanTemp','CleanDerived','CleanHistory')][string]$Kind='CleanTemp',
 [string]$ConfirmDigest='',[string]$Archive='',[switch]$Beep,
 [ValidateRange(1,600)][int]$Interval=10
)
$ErrorActionPreference='Stop'
$PSNativeCommandArgumentPassing='Standard'
$root=Split-Path -Parent $PSScriptRoot
$dir=Join-Path $root "data/interim/definitive_runs/$Run"
if ($Action -eq 'Report') {
    foreach ($scenario in 'primary','strict') {
        $report=Join-Path $dir "$scenario-report.json"
        if (Test-Path -LiteralPath $report) {Get-Content -LiteralPath $report -Raw}
    }
    $record=Get-Content -LiteralPath (Join-Path $dir 'state.json') -Raw|ConvertFrom-Json -AsHashtable -Depth 100
    [ordered]@{run=$Run;complete=$record.fresh_complete;equivalence=$record.equivalence;affected=$record.affected;retired=$record.retired}|ConvertTo-Json -Depth 12
    exit 0
}
if ($Action -in 'Status','Monitor') {
    $path=Join-Path $dir 'status.json'
    do {
        $file=[IO.File]::Open($path,'Open','Read',([IO.FileShare]::ReadWrite -bor [IO.FileShare]::Delete))
        try {
            $reader=[IO.StreamReader]::new($file)
            try {$s=ConvertFrom-Json -InputObject $reader.ReadToEnd()} finally {$reader.Dispose()}
        } finally {$file.Dispose()}
        if ($s.run -ne $Run -or $s.state -notin 'running','failed','interrupted','complete'){throw 'Foreign or invalid status'}
        [ordered]@{
            run=$s.run;scenario=$s.scenario;state=$s.state;position=$s.position;total=$s.total
            notebook=$s.notebook;title=$s.title;stage=$s.stage;validated=@($s.validated).Count
            skipped=$s.skipped;elapsed_run=$s.elapsed_run;elapsed_notebook=$s.elapsed_notebook
            elapsed_stage=$s.elapsed_stage;controller_heartbeat=$s.controller_heartbeat
            kernel=$s.last_kernel_observation;checkpoint=$s.checkpoint;publication=$s.publication
            free_GiB=[math]::Round($s.free_bytes/1GB,2);eta=$s.eta;failure=$s.failure;reason=$s.reason
        }|ConvertTo-Json -Depth 12
        if ($s.state -ne 'running') {
            if ($Beep) {Write-Host ([char]7) -NoNewline}
            if ($s.state -eq 'complete'){exit 0}
            exit 1
        }
        if ($Action -eq 'Status'){exit 0}
        Start-Sleep -Seconds $Interval
    } while ($true)
}
if ($Action -in 'Start','Resume','Correction' -and $Pin -cnotmatch '^[a-f0-9]{64}$'){throw 'Supply the approved review SHA-256'}
if ($Action -eq 'Preflight') {
    if (-not $Expires) {throw 'Set -Expires to an explicit UTC authorization deadline'}
    if (Get-Command powercfg.exe -ErrorAction SilentlyContinue) {
        & powercfg.exe /GETACTIVESCHEME
        & powercfg.exe /QUERY SCHEME_CURRENT SUB_SLEEP
    }
}
$python=Join-Path $root '.venv/Scripts/python.exe'
$env:PYTHONDONTWRITEBYTECODE='1'
$env:PYTHONUTF8='1'
$env:LANG='C.UTF-8'
$env:LC_ALL='C.UTF-8'
$env:PYTHONPATH=Join-Path $root 'src'
$env:PANCANCER_FRESH_REVISION=$null
if ($env:PANCANCER_RUN_POLICY_SHA256) {throw 'Remove the previous run pin from this session'}
Push-Location -LiteralPath $root
try {
    & $python -B -c 'from pancancer_epigenetics.fresh_execution import main; main()' --action $Action --run $Run --owner $Owner --expires $Expires --pin $Pin --attempt $Attempt --kind $Kind --confirm $ConfirmDigest --archive $Archive --amendment $Amendment
    exit $LASTEXITCODE
} finally {Pop-Location}

