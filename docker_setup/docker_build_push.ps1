<#
.SYNOPSIS
    Build (and optionally push) an IMPACTncd_Engl Docker image from ONE named git commit.

.DESCRIPTION
    PowerShell twin of docker_build_push.sh (same behaviour, PowerShell parameter syntax).

    - Builds from a named commit (-Commit <ref>, default HEAD): both the build context AND the
      Dockerfile come from `git archive <commit>`, never from the working tree, so uncommitted
      edits, untracked files and a Dockerfile edited since the commit cannot leak into the image.
    - Labels every image org.opencontainers.image.revision=<full commit sha> (and
      org.opencontainers.image.source). Without it the label is INHERITED from the rocker/r-ver
      base image and names a rocker-versioned2 commit, not one of this repository.
    - [CmdletBinding()] makes a mistyped or unknown parameter (e.g. -Comit) and a second
      positional argument an ERROR. Without it PowerShell silently collects them in $args.
      A commit that does not resolve, or a Dockerfile absent at that commit, is an error too
      (exit 2), checked before Docker is contacted.
    - Reads `.env` next to this script (KEY=value or `export KEY=value` lines) for
      DOCKERHUB_USERNAME, DOCKERHUB_TOKEN, ZENODO_CONCEPT_DOI, DOWNLOAD_DATA,
      DOCKER_BUILD_NETWORK, PREREQ_IMAGE, DATA_IMAGE. A variable already set in the
      environment wins over .env.
    - The image name defaults to the Dockerfile name without its "Dockerfile." prefix,
      lowercased (Docker requires lowercase repository names); the TAG keeps its case
      (tags are case-sensitive and the CI aligns them with git branch names).
    - Pushed images are tagged <DOCKERHUB_USERNAME>/<image-name>:<image-tag>.

    Build context, per Dockerfile (all extracted from `git archive <commit>`):
      Dockerfile.IMPACTncdENGL, Dockerfile.data.IMPACTncdENGL -> the repository root
      any other Dockerfile (e.g. the prerequisite)            -> its docker_setup/ folder

.PARAMETER Dockerfile
    Dockerfile NAME in docker_setup/ (a .\ ./ or docker_setup\ prefix is accepted). It is read
    from the commit, not from disk.
.PARAMETER Commit
    Commit, branch or tag to build from (default: HEAD).
.PARAMETER ImageName
    Image name (default: derived from the Dockerfile name).
.PARAMETER ImageTag
    Image tag (default: local).
.PARAMETER Push
    Push to Docker Hub after a successful build.

.EXAMPLE
    .\docker_build_push.ps1 Dockerfile.IMPACTncdENGL
.EXAMPLE
    .\docker_build_push.ps1 Dockerfile.IMPACTncdENGL -Commit origin/main -ImageTag test
.EXAMPLE
    .\docker_build_push.ps1 Dockerfile.IMPACTncdENGL -Push
#>
[CmdletBinding()]
param (
    [Parameter(Position = 0)][string]$Dockerfile,
    [string]$Commit = "HEAD",
    [string]$ImageName,
    [string]$ImageTag = "local",
    [switch]$Push
)

$ImageSourceUrl = if ($env:IMAGE_SOURCE_URL) { $env:IMAGE_SOURCE_URL } else { "https://github.com/ChristK/IMPACTncd_Engl" }

function Log {
    param ($Message)
    Write-Output "$(Get-Date -Format 'yyyy-MM-dd HH:mm:ss') - $Message"
}

function Stop-WithUsage {
    param ([string]$Message)
    [Console]::Error.WriteLine("Error: $Message")
    [Console]::Error.WriteLine("Usage: docker_build_push.ps1 <Dockerfile> [-Commit <ref>] [-ImageName <name>] [-ImageTag <tag>] [-Push]")
    exit 2
}

# --- Validate arguments (before Docker is contacted) ----------------------------
if (-not $Dockerfile) { Stop-WithUsage "Dockerfile argument is required." }
if (-not $Commit) { Stop-WithUsage "-Commit needs a non-empty value." }
if (-not $ImageTag) { Stop-WithUsage "-ImageTag needs a non-empty value." }
if ($PSBoundParameters.ContainsKey('ImageName') -and -not $ImageName) {
    Stop-WithUsage "-ImageName needs a non-empty value."
}

$ScriptDir = $PSScriptRoot
$RepoRoot = (git -C $ScriptDir rev-parse --show-toplevel 2>$null)
if ($LASTEXITCODE -ne 0 -or -not $RepoRoot) { Stop-WithUsage "$ScriptDir is not inside a git repository." }
$RepoRoot = "$RepoRoot".Trim()

$CommitSha = (git -C $RepoRoot rev-parse --verify --quiet "$Commit^{commit}" 2>$null)
if ($LASTEXITCODE -ne 0 -or -not $CommitSha) {
    [Console]::Error.WriteLine("Error: -Commit '$Commit' does not name a commit in $RepoRoot.")
    exit 2
}
$CommitSha = "$CommitSha".Trim()

# The Dockerfile is a NAME in docker_setup/; a ./ .\ or docker_setup prefix (or this
# folder's absolute path) is tolerated, anything else is refused rather than guessed at.
$DockerfileBase = Split-Path $Dockerfile -Leaf
$DockerfileDir = Split-Path $Dockerfile -Parent
$okDirs = @("", ".", "docker_setup", "./docker_setup", ".\docker_setup", $ScriptDir)
if ($okDirs -notcontains $DockerfileDir) {
    Stop-WithUsage "the Dockerfile must be a file in docker_setup/ (got '$Dockerfile')."
}
$DockerfileRepoPath = "docker_setup/$DockerfileBase"
git -C $RepoRoot cat-file -e "${CommitSha}:${DockerfileRepoPath}" 2>$null
if ($LASTEXITCODE -ne 0) {
    [Console]::Error.WriteLine("Error: $DockerfileRepoPath does not exist at commit $CommitSha ('$Commit').")
    exit 2
}

$CommitInfo = (git -C $RepoRoot log -1 --format='%ci %s' $CommitSha)
Log "Building from commit $CommitSha ('$Commit': $CommitInfo)"
# A commit on no remote-tracking branch is probably local-only: an image pushed from it
# would name a revision nobody else can check out. Warn, do not refuse.
$RemoteBranches = (git -C $RepoRoot branch -r --contains $CommitSha 2>$null)
if (-not $RemoteBranches) { Log "WARNING: commit $CommitSha is on no remote-tracking branch (not pushed?)." }
$Dirty = (git -C $RepoRoot status --porcelain 2>$null)
if ($Dirty) { Log "NOTE: the working tree has uncommitted or untracked changes; they are NOT in the image." }

# --- .env (next to this script); the environment wins over the file ------------
$envFile = Join-Path $ScriptDir ".env"
if (Test-Path $envFile) {
    Get-Content $envFile | Where-Object { $_ -notmatch '^(\s*#|\s*$)' } | ForEach-Object {
        $parts = $_ -split '=', 2
        if ($parts.Length -eq 2) {
            $key = ($parts[0].Trim() -replace '^export\s+', '')
            $value = $parts[1].Trim().Trim('"').Trim("'")
            if (-not (Get-Item -Path "Env:$key" -ErrorAction SilentlyContinue)) {
                [Environment]::SetEnvironmentVariable($key, $value, "Process")
            }
        }
    }
    Log "Config read from $envFile"
}
$DockerHubUsername = $env:DOCKERHUB_USERNAME
$DockerHubToken = $env:DOCKERHUB_TOKEN

# --- Image name: derived from the Dockerfile unless given; name lowercased, tag kept
if (-not $ImageName) {
    $ImageName = ($DockerfileBase -replace '^[Dd]ockerfile\.', '')
}
if ($ImageName -cne $ImageName.ToLower()) {
    Log "Image name '$ImageName' converted to lowercase."
    $ImageName = $ImageName.ToLower()
}
$BuildImageName = "${ImageName}:${ImageTag}"

if ($Push) {
    if (-not $DockerHubUsername) {
        $DockerHubUsername = Read-Host "Enter your Docker Hub username"
    }
    $FullImageName = "${DockerHubUsername}/${ImageName}:${ImageTag}"
    if (-not $DockerHubToken) {
        Log "DOCKERHUB_TOKEN not set. Prompting for manual login..."
        docker login
    } else {
        Log "Logging into Docker Hub..."
        $DockerHubToken | docker login -u $DockerHubUsername --password-stdin
        if ($LASTEXITCODE -ne 0) {
            Log "Docker login failed."
            exit 1
        }
    }
}

# --- Build context: `git archive` of the commit -----------------------------------
# Written to a FILE and extracted with tar: piping `git archive | tar` through
# Windows PowerShell 5.1 passes the bytes through a text pipeline and corrupts them.
Log "Building Docker image..."
$BuildContextDir = Join-Path ([System.IO.Path]::GetTempPath()) ([System.Guid]::NewGuid().ToString())
New-Item -ItemType Directory -Path $BuildContextDir | Out-Null
$ArchiveFile = "$BuildContextDir.tar"
$BuildExitCode = 1
try {
    Log "Creating build context from commit $CommitSha..."
    git -C $RepoRoot archive --format=tar -o $ArchiveFile $CommitSha
    if ($LASTEXITCODE -ne 0) { throw "git archive failed" }
    tar -x -f $ArchiveFile -C $BuildContextDir
    if ($LASTEXITCODE -ne 0) { throw "tar extraction failed" }

    if ($DockerfileBase -eq "Dockerfile.IMPACTncdENGL" -or $DockerfileBase -eq "Dockerfile.data.IMPACTncdENGL") {
        $BuildContext = $BuildContextDir
    } else {
        # e.g. the prerequisite image, whose COPY lines are relative to docker_setup/
        $BuildContext = Join-Path $BuildContextDir "docker_setup"
    }
    $DockerfileInContext = Join-Path (Join-Path $BuildContextDir "docker_setup") $DockerfileBase
    Log "Build context ready at $BuildContext (Dockerfile: $DockerfileRepoPath @ $($CommitSha.Substring(0, 12)))"

    $BuildArgs = @()
    if ($env:ZENODO_CONCEPT_DOI) { $BuildArgs += @("--build-arg", "ZENODO_CONCEPT_DOI=$($env:ZENODO_CONCEPT_DOI)") }
    if ($env:DOWNLOAD_DATA) { $BuildArgs += @("--build-arg", "DOWNLOAD_DATA=$($env:DOWNLOAD_DATA)") }
    if ($env:PREREQ_IMAGE) { $BuildArgs += @("--build-arg", "PREREQ_IMAGE=$($env:PREREQ_IMAGE)") }
    if ($env:DATA_IMAGE) { $BuildArgs += @("--build-arg", "DATA_IMAGE=$($env:DATA_IMAGE)") }
    # Provenance labels on the FINAL image (override the rocker/r-ver base's own).
    $LabelArgs = @("--label", "org.opencontainers.image.revision=$CommitSha",
                   "--label", "org.opencontainers.image.source=$ImageSourceUrl")
    # Optional build network (DOCKER_BUILD_NETWORK=host for hosts whose internal DNS
    # the Docker bridge network cannot reach). Unset = Docker's default network.
    $NetworkArg = @()
    if ($env:DOCKER_BUILD_NETWORK) { $NetworkArg = @("--network", $env:DOCKER_BUILD_NETWORK) }

    docker build --no-cache @NetworkArg @BuildArgs @LabelArgs -f $DockerfileInContext -t $BuildImageName $BuildContext
    $BuildExitCode = $LASTEXITCODE
} catch {
    Log "Error: $_"
    $BuildExitCode = 1
} finally {
    # Clean up the temporary build context and archive
    if (Test-Path $BuildContextDir) { Remove-Item -Recurse -Force $BuildContextDir }
    if (Test-Path $ArchiveFile) { Remove-Item -Force $ArchiveFile }
}

if ($BuildExitCode -eq 0) {
    Log "Docker image built successfully."
} else {
    Log "Docker image build failed."
    exit 1
}

if ($Push) {
    Log "Tagging Docker image for Docker Hub..."
    docker tag $BuildImageName $FullImageName

    Log "Pushing Docker image to Docker Hub..."
    docker push $FullImageName
    if ($LASTEXITCODE -eq 0) {
        Log "Docker image pushed successfully."
    } else {
        Log "Docker push failed."
        exit 1
    }
} else {
    Log "Skipping Docker push as -Push switch was not provided."
}

# Display the final Docker image name
Log "Final Docker image name: $BuildImageName (org.opencontainers.image.revision=$CommitSha)"
