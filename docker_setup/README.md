# IMPACTncd_England Docker Setup

Cross-platform Docker configuration and setup scripts for the **IMPACTncd England** microsimulation project. Two entry points cover the common workflows:

- **`setup_user_docker_env.{sh,ps1}`** — pulls a pre-built image from Docker Hub and runs the model. Most users want this.
- **`setup_dev_docker_env.{sh,ps1}`** — builds the prerequisite image locally from `Dockerfile.prerequisite.IMPACTncdENGL` and mounts the project source into the container. Use this when you're modifying the model code or its dependency lists.

---

## 📋 Table of Contents

- [Prerequisites](#-prerequisites)
- [Quick Start — running simulations](#-quick-start--running-simulations)
- [Mount points](#-mount-points)
- [Sharing the image across a team (one server)](#-sharing-the-image-across-a-team-one-server)
- [Docker images](#-docker-images)
- [Troubleshooting](#-troubleshooting)
- [Cleanup](#-cleanup)
- [Developer documentation](#-developer-documentation)

---

## 💾 Prerequisites

### Install Docker

- **Windows:** [Docker Desktop for Windows](https://docs.docker.com/desktop/install/windows-install/)
- **macOS:** [Docker Desktop for Mac](https://docs.docker.com/desktop/install/mac-install/)
- **Linux:** [Ubuntu](https://docs.docker.com/engine/install/ubuntu/) · [Debian](https://docs.docker.com/engine/install/debian/) · [Fedora](https://docs.docker.com/engine/install/fedora/) · [CentOS / Rocky Linux](https://docs.docker.com/engine/install/centos/)

### Platform-specific requirements

**Windows**
- PowerShell 5.1+ (preinstalled on Windows 10/11).
- WSL2 backend strongly recommended for Docker Desktop.
- If your YAML config uses Windows-style absolute paths (e.g. `output_dir: C:/data/...`), the scripts auto-translate them to the correct WSL mount path via `wsl.exe wslpath -u`. This works correctly even when `/etc/wsl.conf` sets a non-default `[automount] root` (e.g. `/mnt/host/`).

**macOS**
```bash
brew install coreutils   # provides gsha256sum
```

**Linux**
```bash
sudo usermod -aG docker $USER   # then log out and back in
```

---

## 🚀 Quick Start — running simulations

> **New here, or not a developer?** For a gentle, step-by-step walkthrough that
> starts from installing Docker on Windows, macOS, or Linux and ends with you
> running your own scenarios, follow the **[Installation & Getting-Started Guide](INSTALLATION_GUIDE.md)**.
> The section below is the terser reference for people already comfortable with
> a terminal.

**Get the scripts first** (the model code and data live inside the Docker
image — you only need this repository's scripts and config):

```bash
git clone https://github.com/ChristK/IMPACTncd_Engl.git
cd IMPACTncd_Engl/docker_setup
```

### Standalone ("drop-in folder") mode — no clone needed

If you just want to run simulations with your own config, you don't need to
clone the repo. Make a folder for your run, drop in **the one launcher script**
for your OS plus your own `sim_design*.yaml` (and, optionally, your scenario and
`simulate*.R` / `simulation*.R` run scripts — keep them at the **top level** of the
folder, not in a subfolder: see [the `scenarios/` caveat](#what-the-image-does-not-contain)),
and run it with **no arguments**:

```text
my_run/
  setup_user_docker_env.sh        # or .ps1 on Windows
  sim_design_testing.yaml         # your config (the only *.yaml here)
  simulate_testing.R              # optional run script
```

```bash
cd my_run
./setup_user_docker_env.sh            # Linux/macOS  — interactive shell
./setup_user_docker_env.sh -Run       # ...or auto-run simulate_testing.R and exit
```
```powershell
cd my_run
.\setup_user_docker_env.ps1           # Windows
.\setup_user_docker_env.ps1 -Run
```

The launcher then:

- **auto-detects the single `sim_design*.yaml`** in the folder (if there's more
  than one, it asks you to pick with `-SimDesignYaml`);
- **merges the folder's files into the model root** `/IMPACTncd_England` (via
  symlinks created at container start), so your config and scripts sit alongside
  `global.R` — referenced with **no subfolder prefix** and no paths to pass. A
  user file whose name clashes with a model file is skipped with a note (the
  model's copy wins), so no model file is ever shadowed. Note this cuts both
  ways: it is *your* clashing file that gets left out, which matters most for a
  subfolder named `scenarios/` — see
  [the `scenarios/` caveat](#what-the-image-does-not-contain);
- resolves **relative** `output_dir`/`synthpop_dir` (e.g. `./outputs`) against
  the folder itself, so results land right next to your config on the host;
- exposes the config path inside as `$SIM_DESIGN_YAML`, so a run script can do
  `Simulation$new(Sys.getenv("SIM_DESIGN_YAML"))` regardless of the working dir.

Inside the interactive shell your files sit right in the model folder — no prefix:
```r
source("global.R")
IMPACTncd <- Simulation$new("sim_design_testing.yaml")
IMPACTncd$run(1:10, multicore = TRUE, "sc0")$export_summaries(multicore = TRUE)
# ...or just: source("simulate_testing.R")
```

With `-Run`, the folder's run script is executed via `Rscript` and the
container exits when it finishes — good for unattended runs. Without `-Run`
**nothing runs by itself**: you get an interactive shell, and the launcher
prints the run script it detected plus the exact `-Run` command that would execute
it. (Your run script references its config as just `<name>.yaml`, or via
`Sys.getenv("SIM_DESIGN_YAML")`.)

**Which script does `-Run` execute?** It prefers a single `simulate*.R` or
`simulation*.R`, and otherwise accepts any single `*.R`. If the folder holds
several candidates it refuses to guess — name the one you want:

```bash
./setup_user_docker_env.sh -Run simulation_ineq2.R     # bash shorthand
./setup_user_docker_env.sh -RunScript simulation_ineq2.R
```
```powershell
.\setup_user_docker_env.ps1 -RunScript simulation_ineq2.R
```

`-RunScript` works in **both** shells and **implies `-Run`** — so you never need
to pass both, and the second form is one command line you can paste on either OS.
PowerShell has no `-Run <file>` shorthand: a `[switch]` cannot take a value there.

Both scripts accept the same parameters. Note that `--UseVolumes` is a double-dash flag in bash but `-UseVolumes` in PowerShell — that's a PowerShell convention, not a typo.

### Linux / macOS (Bash)

The bash script uses **flag-style** arguments (`-Tag value`), not positional.

```bash
cd docker_setup

# Default: pulls chriskypri/impactncdengl:main from Docker Hub.
# NOTE: with no -SimDesignYaml this uses the repo's inputs/sim_design.yaml —
# the maintainer's own config (paths + core counts). On a shared machine,
# always pass -SimDesignYaml pointing at your own copy.
./setup_user_docker_env.sh

# Specific Docker Hub tag
./setup_user_docker_env.sh -Tag v1.0.0

# Locally built image (build first — see "Building images locally" below)
./setup_user_docker_env.sh -Tag local

# Custom YAML
./setup_user_docker_env.sh -SimDesignYaml /path/to/my_sim_design.yaml

# Mount a scenarios directory at /IMPACTncd_England/scenarios in the container
./setup_user_docker_env.sh -ScenariosDir /path/to/my_scenarios

# Use Docker volumes instead of bind mounts (recommended on Windows / macOS)
./setup_user_docker_env.sh --UseVolumes

# Combine options
./setup_user_docker_env.sh -Tag v1.0.0 -ScenariosDir /path/to/scenarios --UseVolumes
```

### Windows (PowerShell)

```powershell
cd docker_setup

# Default: pulls chriskypri/impactncdengl:main from Docker Hub
.\setup_user_docker_env.ps1

# Specific Docker Hub tag
.\setup_user_docker_env.ps1 -Tag "v1.0.0"

# Locally built image
.\setup_user_docker_env.ps1 -Tag "local"

# Custom YAML
.\setup_user_docker_env.ps1 -SimDesignYaml "C:\path\to\my_sim_design.yaml"

# Mount a scenarios directory at /IMPACTncd_England/scenarios in the container
.\setup_user_docker_env.ps1 -ScenariosDir "C:\path\to\my_scenarios"

# Use Docker volumes
.\setup_user_docker_env.ps1 -UseVolumes

# Combine options
.\setup_user_docker_env.ps1 -Tag "v1.0.0" -ScenariosDir "..\scenarios" -UseVolumes
```

### Parameters

| PowerShell | Bash | Description |
|---|---|---|
| `-Tag <name>` | `-Tag <name>` | Image tag. Default: `main`. |
| `-ScenariosDir <path>` | `-ScenariosDir <path>` | Optional. Mounted at `/IMPACTncd_England/scenarios` — which the image ships **empty**, on purpose (see [What the image does *not* contain](#what-the-image-does-not-contain)). |
| `-SimDesignYaml <path>` | `-SimDesignYaml <path>` | Path to YAML config. Default: **auto-detect** a single `sim_design*.yaml` next to the script (standalone mode); otherwise the repo's `inputs/sim_design.yaml`. |
| `-Run` | `-Run [<file>]` | Standalone mode only. Auto-run the folder's run script via `Rscript`, then exit (default is an interactive shell). Bash accepts an optional run script name; PowerShell uses `-RunScript` for that. |
| `-RunScript <file>` | `-RunScript <file>` | Standalone mode only. Name the run script `-Run` should execute, for a folder holding several `.R` files. **Implies `-Run`.** The file must sit directly in the folder. |
| `-UseVolumes` | `--UseVolumes` | Use Docker volumes instead of bind mounts. |

### What happens when you run the script

1. **Pulls the Docker image** from Docker Hub (if not already cached).
2. **Reads your `sim_design.yaml`** to find `output_dir` and `synthpop_dir`.
3. **Creates those host directories** if they don't exist.
4. **Starts the container** — an interactive shell by default; with `-Run`
   (standalone mode) it instead runs the folder's run script (preferring a
   single `simulate*.R` / `simulation*.R`, else any single `*.R`, else the one
   you name) and then exits.
5. **Runs as your user** (UID/GID auto-detected, including your supplementary
   groups) — not root — so files you create belong to you and group-based
   permissions on shared folders (e.g. a team synthpop cache) work inside the
   container. *(Supplementary-group forwarding is currently implemented in the
   bash launchers only; the PowerShell scripts pass just UID/GID.)*

Once inside the container you land in a **bash shell** — start R first
(type `R`), then:
```r
source("global.R")
IMPACTncd <- Simulation$new("./inputs/sim_design.yaml")
IMPACTncd$run(1:10, multicore = TRUE, "sc0")$export_summaries(multicore = TRUE)
```

In **standalone mode** don't use the baked-in config above — point at your own,
which is merged into the model folder: `Simulation$new("<your-sim_design>.yaml")`
(or `Simulation$new(Sys.getenv("SIM_DESIGN_YAML"))`).

---

## 📁 Mount points

| Host | Container | Description |
|---|---|---|
| (built into image) | `/IMPACTncd_England` | Project source. The image already contains it; no host project mount is needed. |
| `output_dir` from YAML | `/outputs` | Simulation outputs (lifecourse, summaries, etc.). |
| `synthpop_dir` from YAML | `/synthpop` | Synthetic population cache. |
| `-ScenariosDir` (optional) | `/IMPACTncd_England/scenarios` | Custom scenario scripts. The image ships this folder **empty** — the repo's own `scenarios/` is deliberately not baked in. |
| working folder (standalone mode) | merged into `/IMPACTncd_England` | Your folder's files are symlinked into the model root (no subfolder); name clashes with model files are skipped. The config is also at `$SIM_DESIGN_YAML`. |

### Bind mount mode (default)
Host directories are mounted directly. Real-time visibility, lower overhead. Recommended on Linux.

### Volume mode (`--UseVolumes` / `-UseVolumes`)
The script creates Docker-managed volumes for the output and synthpop directories, runs the container against them, then rsyncs results back to the host directories on exit and removes the volumes. Recommended on Windows and macOS where bind mounts have higher I/O overhead.

---

## 👥 Sharing the image across a team (one server)

If several people use the **same server**, they do **not** each need their own
~34 GB copy of the image. Docker stores an image **once**, in the shared daemon's
storage (`docker info` → *Docker Root Dir*), and every user runs their own
lightweight container on top of it. The extra disk cost per teammate is
essentially the size of their **own simulation outputs** — not the image, and
not the ~13 GB of Zenodo data baked into it.

### What's shared vs. per-user

| Thing | Shared or per-user? | Where it lives |
|---|---|---|
| The `impactncdengl` image (code + ~13 GB Zenodo data) | **Shared — stored once** | Daemon storage (`Docker Root Dir`) |
| The running container | Per-user, ephemeral (`--rm`) | Thin writable layer, a few MB |
| `output_dir` (simulation results) | **Per-user** | Host dir from each user's YAML → `/outputs` |
| `synthpop_dir` (synthetic population cache) | Per-user by default; **can be shared read-write** (group/ACL access works in-container — the launcher forwards your supplementary groups) | Host dir from YAML → `/synthpop` |
| Scenario scripts + config | Per-user | Your run folder → merged into `/IMPACTncd_England` (standalone mode); or `-ScenariosDir` → `/IMPACTncd_England/scenarios` |

### One-time setup (per teammate)

1. **Grant Docker access.** An admin adds each teammate to the `docker` group
   (membership is root-equivalent on the host — only add trusted users):
   ```bash
   sudo usermod -aG docker <username>   # teammate then logs out and back in
   docker info                          # they verify they can reach the daemon
   ```
2. **First run pulls once; everyone else reuses it.** The first person to run
   `setup_user_docker_env.sh` pulls `chriskypri/impactncdengl:main`. Every
   subsequent user's `docker pull` finds it already present and downloads
   nothing — there is still exactly one copy on disk.

### Each teammate runs their own container

Give each person their **own** `output_dir` (set in their YAML) so results
don't collide. For `synthpop_dir`, the recommended team pattern is **one
shared cache folder** (see the tip below) so the synthetic population is
generated once — per-user synthpop folders are the fallback when teammates
run *different* populations. If your team has a server-specific handout
(e.g. a TEAM_QUICKSTART), **its paths win** over the generic examples here.
On Linux keep the **default bind-mount mode** — do **not** pass
`--UseVolumes` (that path is for macOS/Windows and creates an extra
per-user volume copy).

#### Example — own config + scripts in one folder (standalone mode)

Say teammate *alice* keeps a run folder holding the launcher, her config, and
her scenario script:

```
/home/alice/myrun/
├── setup_user_docker_env.sh   # the launcher (copied here once)
├── my_sim_design.yaml         # output_dir:   /mnt/storage_fast/alice/outputs
│                              # synthpop_dir: <the team's shared cache folder>
└── simulate_England.R         # her scenario script(s)
```

She launches her own container from the shared image — from **inside that
folder**, with **no path arguments**:

```bash
cd /home/alice/myrun
bash setup_user_docker_env.sh          # interactive; add -Run to auto-run + exit
```

The launcher auto-detects `my_sim_design.yaml`, reads its `output_dir` /
`synthpop_dir` (→ `/outputs` and `/synthpop`), and merges her folder's files
into the model root `/IMPACTncd_England`. Inside the container she runs her
scenario — no subfolder prefix:
```r
source("global.R")
source("simulate_England.R")   # merged into the model folder
```

> Prefer explicit flags? `-SimDesignYaml <yaml> -ScenariosDir <dir>` still work
> (scenarios then mount at `/IMPACTncd_England/scenarios` instead) — handy when
> config and scripts live in separate folders.

> **Tip — share the synthpop cache to save disk.** If teammates run the *same*
> synthetic population, point everyone's `synthpop_dir` at **one common folder**
> so the population is generated once instead of per user. Keep each person's
> `output_dir` **separate** — that's where their distinct results go.

### Don't share one literal container

Everyone should run their **own** container from the shared image (exactly what
the script does). Having several people `docker exec` into a single
long-running container saves **no** disk — the image is already shared — and
gives them one shared R session and working directory where they overwrite each
other's state. **Same image + separate containers** is both cheaper and safer.

---

## 🐳 Docker images

### Image selection logic

| `-Tag` value | Image used | Source |
|---|---|---|
| `main` (default) | `chriskypri/impactncdengl:main` | Docker Hub |
| `local` | `impactncdengl:local` | Local Docker registry — build first (see [Developer documentation](#-developer-documentation)) |
| anything else, e.g. `v1.0.0` | `chriskypri/impactncdengl:<tag>` | Docker Hub |

### Available remote tags

https://hub.docker.com/r/chriskypri/impactncdengl/tags

---

## ❓ Troubleshooting

**"Cannot connect to the Docker daemon"**
- Windows / macOS: ensure Docker Desktop is running (check the system tray).
- Linux: `sudo systemctl start docker`.
- Verify with `docker info`.

**"Failed to pull Docker image"**
- Confirm the tag exists at https://hub.docker.com/r/chriskypri/impactncdengl/tags.
- For private repositories: `docker login` first.
- To verify a *local* image exists, use `docker image inspect impactncdengl:local` — `docker pull` only works for remote images.

**Linux — "permission denied" on the Docker socket**
```bash
sudo usermod -aG docker $USER   # then log out and back in
groups                          # should show 'docker'
```

**Windows — "Execution policy" error**
```powershell
Set-ExecutionPolicy -Scope Process -ExecutionPolicy Bypass
```

**Windows + WSL — bind mount paths**
The scripts auto-translate Windows-style absolute paths (`C:/...`) via `wsl.exe wslpath -u`. If you see a warning that wsl.exe wasn't found and the script is falling back to a legacy `/c/...` form, your daemon is likely Hyper-V-backed or running on a host without WSL — either install WSL or switch to POSIX paths in your YAML.

**Container runs out of memory**
Edit your `sim_design.yaml` and reduce:
- `clusternumber` **and** `clusternumber_export` first — fewer parallel cores,
  less RAM (~10 GB per core).
- `n` and `num_chunks` — smaller synthetic population. ⚠️ If your team shares
  a synthpop cache, changing these forks/invalidates it — coordinate first.

**Specific apt versions failing**
The intelligent installer in `Dockerfile.prerequisite.IMPACTncdENGL` automatically substitutes the closest available version and prints a `PACKAGE VERSION UPDATES DETECTED` block at the end of the build. Run `update-apt-packages.sh --interactive` (PowerShell: `update-apt-packages.ps1 -Interactive`) to fold those substitutions back into `apt-packages.txt`.

---

## 🧹 Cleanup

> ⚠️ **On a shared server these commands affect everyone using the daemon** —
> images are stored once and shared, so removing one (or pruning) takes it
> away from every user. Coordinate before cleaning up.

```bash
# User-facing images
docker rmi chriskypri/impactncdengl:main impactncdengl:local

# Local build artifacts (the data image is the big one, ~33 GB unpacked;
# rsync-alpine is created by --UseVolumes runs)
docker rmi data.impactncdengl:local rsync-alpine

# Dev-facing image (built by setup_dev_docker_env.{sh,ps1})
docker rmi prerequisite.impactncdengl:local

# Remove all unused images and stopped containers
docker system prune

# Remove everything including volumes (⚠️ destructive)
docker system prune -a --volumes
```

---

## 📬 Need help?

- Check the [main project README](../README.md).
- Review the [vignettes](../Rpackage/IMPACTncd_England_model_pkg/vignettes/) for simulation guidance.
- Open an issue on GitHub or contact the project maintainers.

---

# 🔧 Developer documentation

The following sections are for developers who need to build Docker images or maintain the package system.

---

## 🛠 Building images locally

### Developer workflow — `setup_dev_docker_env.{sh,ps1}`

This script builds `prerequisite.impactncdengl:local` from `Dockerfile.prerequisite.IMPACTncdENGL` and runs the container with your project source mounted at `/IMPACTncd_England`. It auto-rebuilds the image when any of `Dockerfile.prerequisite.IMPACTncdENGL`, `apt-packages.txt`, `r-packages.txt`, or `entrypoint.sh` changes (tracked via a hash file in this directory).

```bash
# Linux/macOS
./setup_dev_docker_env.sh                              # bind-mount mode
./setup_dev_docker_env.sh ../inputs/sim_design_test.yaml
./setup_dev_docker_env.sh --UseVolumes

# Windows
.\setup_dev_docker_env.ps1
.\setup_dev_docker_env.ps1 -SimDesignYaml "..\inputs\sim_design_test.yaml"
.\setup_dev_docker_env.ps1 -UseVolumes
```

The dev script does not accept `-Tag` — its image name is fixed.

### Building images with `docker_build_push.{sh,ps1}`

The project uses a **three-layer architecture**, so that frequent code changes do not trigger a ~13 GB data re-download and the dev base stays lean:

1. **Prerequisite image** (`prerequisite.impactncdengl:local`) — base R environment with all system/R dependencies. The dev workflow runs this with your source mounted on top.
2. **Data image** (`data.impactncdengl`) — prerequisite **+ ~13 GB of model data downloaded from Zenodo**. Rebuilt only when the Zenodo data (or the prerequisite) changes. Published to Docker Hub tagged by **Zenodo version** (see `build_push_data.sh` below).
3. **Model image** (`impactncdengl:local`) — data **+ model code** (from your checkout or GitHub) + the built package. Rebuilt on code changes; the data is **inherited** from the data image, so it is **not** re-downloaded (~33 GB total). The repo's `scenarios/` folder is **excluded** — see below.

#### What the image does *not* contain

The model image carries the framework, the default `inputs/sim_design.yaml` and the
Zenodo data — but **not** the repository's `scenarios/` folder (the per-locality and
per-paper simulation scripts and their `sim_design_*.yaml` files). Those are
project-specific working files that go stale independently of the code, and
`/IMPACTncd_England/scenarios` is exactly where `-ScenariosDir` mounts **your** scenarios
folder — so a baked-in copy would be shadowed the moment it mattered. The image keeps the
path as an empty, writable mount point.

Bring your own scenario either way:

- **standalone mode** — keep `sim_design_*.yaml` + your `.R` script next to `setup_user_docker_env.sh`; they are merged into the model root (no subfolder prefix), **or**
- **`-ScenariosDir <dir>`** — mount a folder at `/IMPACTncd_England/scenarios`.

> **Don't name a subfolder `scenarios/` in standalone mode.** The launcher symlinks
> your folder's entries into the model root and skips any name that already exists
> there, so a `scenarios/` subfolder of your own is passed over with a `NOTE: …
> keeping the model version` line on stderr — and the "model version" it keeps is the
> empty mount point, so your scripts simply won't be there. Keep them at the **top
> level** of your folder, or pass `-ScenariosDir <your folder>/scenarios`, which mounts
> them at that path. The two options compose, and the skip is then exactly what you
> want: `ln -s` into an existing directory writes the link **inside** it, so without
> the skip you would get a self-referential `scenarios/scenarios` link deposited in
> your own mounted folder — visible on the host, and an outright
> `Read-only file system` error if you mounted it read-only.

Mechanically, each of the three ways code can enter the image excludes it separately:
`Dockerfile.IMPACTncdENGL` prunes `scenarios/` in the same `RUN` as the code copy/clone
(so the files never enter a layer), `.dockerignore` keeps it out of the copy-method
build context, and `build_model_via_commit.sh` excludes it from its `git archive`
pathspec. The Dockerfile and the commit fallback both then **fail the build** if the
folder is not empty. To ship a scenario inside a custom image, add it under a different
path.

> **How images reach Docker Hub:** the **model** image is built and pushed by
> GitHub Actions on every push (and on manual dispatch); the **prerequisite**
> image is rebuilt only when its input files change or a new branch needs
> bootstrapping (`.github/workflows/build_push_prerequisite_*.yml`,
> `build_push_impactncdengl.yml`).
> The **data** image is published **manually** with `build_push_data.sh` (below),
> because it is large and changes rarely. The model build builds FROM existing
> data layers (the local `:local` tag, or pulled from Docker Hub via
> `DATA_IMAGE`) — it **never re-downloads from Zenodo**.
> A CI **freshness guard** (`data_image_freshness_guard.yml`, on every push to
> main + weekly) keeps the manual step honest: it fails the build on main —
> with rebuild instructions — whenever the published data image is older than
> the last **content** change to the files that determine it, and whenever
> `impactncdengl:main` is older than the data image (a missed post-data-push
> model rebuild). "Content" is literal: for the Dockerfiles and R sources a
> line-ending-only rewrite is skipped (it cannot change the build), while the
> `.sh` scripts and package lists stay strict, because a stray CR there breaks
> a shebang or rides into a package name. Run it locally before pushing with
> `auxil/test_data_image_freshness_guard.sh --live`; the same script without
> `--live` is the offline regression suite for the guard itself.

Build the three layers in order:

```bash
cd docker_setup

# 1. Prerequisite (R environment) — rebuild only when apt/R packages change
./docker_build_push.sh Dockerfile.prerequisite.IMPACTncdENGL

# 2. Data (downloads ~13 GB from Zenodo) — rebuild only when the data changes.
#    Local-only :local build:
./docker_build_push.sh Dockerfile.data.IMPACTncdENGL
#    ...or build + tag by Zenodo version + push to Docker Hub (see below):
./build_push_data.sh

# 3. Model image (code on top of the data; no Zenodo re-download)
./docker_build_push.sh Dockerfile.IMPACTncdENGL

# ...from a named commit instead of HEAD, e.g. exactly what GitHub's main holds
./docker_build_push.sh Dockerfile.IMPACTncdENGL --commit origin/main

# Build and push the model image to Docker Hub (requires DOCKERHUB_USERNAME / DOCKERHUB_TOKEN)
./docker_build_push.sh Dockerfile.IMPACTncdENGL --push
```

#### Parametrized base images (`DATA_IMAGE` / `PREREQ_IMAGE`)

The data and model Dockerfiles take their base image from a build-arg, defaulting to the local `:local` tags so the commands above work unchanged:

- `Dockerfile.IMPACTncdENGL`: `ARG DATA_IMAGE=data.impactncdengl:local` → `FROM ${DATA_IMAGE}`
- `Dockerfile.data.IMPACTncdENGL`: `ARG PREREQ_IMAGE=prerequisite.impactncdengl:local` → `FROM ${PREREQ_IMAGE}`

That lets a build point `FROM` at a published image on Docker Hub without editing the Dockerfile — e.g. build the model image on top of the versioned data layer (the model CI does this, resolving `data.impactncdengl:<branch>` first and falling back to `:latest`):

```bash
docker build --build-arg DATA_IMAGE=chriskypri/data.impactncdengl:latest \
  -f Dockerfile.IMPACTncdENGL -t impactncdengl:local <context>
```

#### Data image: built locally, tagged by Zenodo version — `build_push_data.sh`

The data layer is large (~33 GB) and changes rarely, so it is **not** built in CI — it is built **locally** and published to Docker Hub, tagged by the Zenodo data version so downstream images can pin or float against it:

```bash
./build_push_data.sh
```

This script keys off the **checked-out git branch**:

- **on `main`** it maintains the canonical images:
  1. Resolves the published Zenodo data version (via `print_zenodo_version.R`, which reads `record$metadata$version` for the concept DOI — anonymous, no token).
  2. Builds the data image (clean git-tracked context, ~13 GB Zenodo download) from `prerequisite.impactncdengl:local`.
  3. Pushes `chriskypri/data.impactncdengl:<version>` (immutable) **and** `:latest` (moving alias), and leaves a local `data.impactncdengl:local`.
- **on any other branch** it produces a **branch-scoped** image instead — for
  branches whose prerequisite/data inputs diverge from main:
  - builds `FROM` the branch's **CI-built** prerequisite
    (`chriskypri/prerequisite.impactncdengl:<branch>`, falling back to the local
    `:local` with a warning if CI hasn't built it yet), and
  - pushes **only** `chriskypri/data.impactncdengl:<branch>` — it never moves
    `:latest` or the version tag (those belong to main).
  The model CI resolves `data.impactncdengl:<branch>` first and falls back to
  `:latest`, so branches **without** a branch data image automatically keep
  using main's environment, and branches **with** one get their own — no
  workflow edits needed. (A pre-existing branch must contain the branch-aware
  workflow files — merge main into it once if its CI still hardcodes `:latest`.)

Run it whenever the Zenodo data record changes, after prerequisite inputs change on main (pull the CI-built prereq and retag it as `:local` first — faster than rebuilding), or on a branch that needs its own environment. Requires `DOCKERHUB_USERNAME` / `DOCKERHUB_TOKEN` (and optionally `ZENODO_CONCEPT_DOI` to override the default record) — set them in `.env`.

#### Model data from Zenodo

The model data (input data + pre-computed PARFs/RR tables) is **not** stored in git and is **not** bundled from your local copy. The **data image** runs `download_zenodo_data.R`, which downloads the published, public data record from Zenodo (concept DOI `10.5281/zenodo.20812409`) anonymously — **no Zenodo account or token is required**. This keeps the build context tiny and means you do **not** need a local copy of the data to build the images.

Control the data step with build args (or the matching variables in `.env`):

```bash
# Build a data-less data image (e.g. to download at runtime instead)
docker build --build-arg DOWNLOAD_DATA=false -f Dockerfile.data.IMPACTncdENGL -t data.impactncdengl:nodata <context>

# Build the data image from a specific Zenodo record/version
docker build --build-arg ZENODO_CONCEPT_DOI=10.5281/zenodo.NNNN -f Dockerfile.data.IMPACTncdENGL -t data.impactncdengl:local <context>
```

If you build a data-less model image, download the data inside the running container with:

```r
IMPACTncd <- Simulation$new("inputs/sim_design.yaml")
IMPACTncd$zenodo_connect()       # anonymous, defaults to the published record
IMPACTncd$zenodo_download_all()
```

Both `docker_build_push.sh` and `docker_build_push.ps1` derive the image name from the Dockerfile filename, so the local commands above produce `prerequisite.impactncdengl:local`, `data.impactncdengl:local`, and `impactncdengl:local` — the defaults the `ARG`-based `FROM` lines (`DATA_IMAGE` / `PREREQ_IMAGE`, above) and `setup_user_docker_env.{sh,ps1}` expect. Both lowercase the image **name** (Docker requires it) and keep the **tag**'s case. Branch-tagged data builds (`build_push_data.sh`) are bash-only.

#### If the model build fails with `blob ... not found` (containerd GC race)

On hosts using the **containerd image store** with an aggressive garbage collector, the model-image `docker build` can fail at the export step with:

```
failed to extract layer sha256:...: blob sha256:... not found
```

This is a **host infrastructure** issue, not a problem with the Dockerfile: containerd's GC evicts a base layer's *content* blob while the build is running. (The image still *runs* — running uses the unpacked snapshot store — but buildkit cannot compose a child image without the content blob.) The data image usually builds fine; the model image, which re-reads an older base blob at export, is the one that trips it. Re-pulling the base (`docker pull rocker/r-ver:4.6.0`) repopulates the blob but the GC can re-evict it mid-build, so it is not a reliable fix.

**Reliable workaround** — build the model image with `docker commit` instead of buildkit (it never re-reads base content blobs). After building the data image, run:

```bash
./build_model_via_commit.sh        # data.impactncdengl:local -> impactncdengl:local
```

This mirrors `Dockerfile.IMPACTncdENGL` step-for-step (merge code over the data layer, build + install the package, refresh the entrypoint, chmod, then snapshot — the snapshot must come **after** the chmod, and with whole-second mtimes, or the model needlessly reinstalls the package on first run) and produces an identical, runnable image. The proper long-term fix is on the host: tune the containerd GC (`io.containerd.gc.v1.scheduler` thresholds in `/etc/containerd/config.toml`) so it does not evict blobs referenced by in-flight builds.

### Build script options

```
docker_build_push.sh <Dockerfile> [--commit <ref>] [--image-name <name>] [--image-tag <tag>] [--push]
docker_build_push.ps1 <Dockerfile> [-Commit <ref>] [-ImageName <name>] [-ImageTag <tag>] [-Push]
```

| Option | Description |
|---|---|
| `<Dockerfile>` | Required. A Dockerfile **name** in `docker_setup/` (read from the commit, not from disk). |
| `--commit` / `-Commit` | Commit, branch or tag to build from (default: `HEAD`). |
| `--image-name` / `-ImageName` | Image name (default: derived from Dockerfile filename, lowercased). |
| `--image-tag` / `-ImageTag` | Image tag (default: `local`; case is kept). |
| `--push` / `-Push` | Push to Docker Hub after a successful build. |

**What is built.** Both the build context and the Dockerfile come from
`git archive <commit>` — the repository root for the data and model images, its
`docker_setup/` folder for the prerequisite — never from the working tree, so
uncommitted edits, untracked files (`.env` included) and a Dockerfile edited since the
commit cannot reach the image. Every image is labelled
`org.opencontainers.image.revision=<full commit sha>` (and
`org.opencontainers.image.source`), so `docker inspect` names its exact commit.
Without that label an image shows the value **inherited from the `rocker/r-ver` base**,
which names a rocker-versioned2 commit, not one of this repository. The script warns
when the commit is on no remote-tracking branch: an image pushed from a local-only commit
names a revision nobody else can check out — use e.g. `--commit origin/main`.

**Errors, not guesses.** A mistyped or unknown option (`--comit`, `-Comit`), a missing
option value, a second Dockerfile, a commit that does not resolve, or a Dockerfile that
does not exist at the commit stops the script before Docker is contacted (exit 2 for the
bash script's usage errors). The PowerShell script uses `[CmdletBinding()]`; without it,
PowerShell silently collects unknown parameters in `$args`.

Offline tests (fake `docker` on `PATH`, nothing is built or pushed):
`auxil/test_docker_build_push.sh [--variant sh|ps1]`.

Push credentials come from the environment or a `.env` file alongside the script:
```
export DOCKERHUB_USERNAME=yourusername
export DOCKERHUB_TOKEN=youraccesstoken
```

Other `.env` / environment options the build scripts honor:
- `DOCKER_BUILD_NETWORK=host` — build with host networking (for hosts whose
  internal DNS is unreachable from Docker's default bridge network).
- `ZENODO_CONCEPT_DOI` / `DOWNLOAD_DATA` — data-image build args (see above).
- `PREREQ_IMAGE` / `DATA_IMAGE` — base-image overrides forwarded as
  `--build-arg`s. A value set by the **caller's environment takes precedence
  over `.env`** (build_push_data.sh relies on this to select the branch
  prerequisite), and the scripts print a NOTE whenever an override is active.

### Disk space

The data and model images are large (~33 GB unpacked, ~15 GB compressed) because the model data (downloaded from Zenodo into the data image) is baked in. The data-image build also temporarily needs ~13 GB to download and extract the data. Make sure Docker has room:
- **Linux:** check the `/var` partition or set `data-root` in `/etc/docker/daemon.json`.
- **Windows / macOS:** check Docker Desktop disk allocation in settings.

### Verbose builds (see package version substitutions)

```bash
# Bash
docker build -f Dockerfile.prerequisite.IMPACTncdENGL --progress=plain --no-cache -t my-image . 2>&1 \
  | grep -E "(Processing package|Successfully installed|Version.*not available|Installing available|PACKAGE VERSION)"
```

```powershell
# PowerShell
docker build -f Dockerfile.prerequisite.IMPACTncdENGL --progress=plain --no-cache -t my-image . 2>&1 `
  | Select-String -Pattern "(Processing package|Successfully installed|Version.*not available|Installing available|PACKAGE VERSION)"
```

---

## 📦 Package management

### System packages — `apt-packages.txt`

Pinned Ubuntu / Debian package versions:
```
automake=1:1.16.5-1.3ubuntu1
cmake=3.28.3-1build7
git=1:2.43.0-1ubuntu7.3
```

The intelligent installer (`install_packages.sh`) falls back to the nearest available version when a pinned version has been rotated out of the apt repository, and reports what it substituted.

### R packages — `r-packages.txt`

Installed from the Posit Package Manager snapshot whose date is the first line of `r-packages.txt`. The snapshot URL pins the versions; this file just lists the package names.

```
# CRAN snapshot date: 2026-06-22
data.table
ggplot2
fst
```

### Updating pinned package versions

When a build reports unavailable apt versions, refresh `apt-packages.txt`:

```bash
# Linux/macOS
./update-apt-packages.sh -i              # interactive
./update-apt-packages.sh -f build.log    # from a build log file

# Long-form aliases also work: --interactive, --file
```

```powershell
# Windows
.\update-apt-packages.ps1 -Interactive
.\update-apt-packages.ps1 -BuildLogFile "build.log"
```

To bump the R package snapshot, edit the first line of `r-packages.txt` and rebuild the prerequisite image.

---

## 🔄 Development workflow

1. **Make code changes** in the R package or project files.
2. **Rebuild the main image:**
   ```bash
   ./docker_build_push.sh Dockerfile.IMPACTncdENGL
   ```
3. **Test locally:**
   ```bash
   ./setup_user_docker_env.sh -Tag local
   ```
4. **Push to Docker Hub when ready:**
   ```bash
   ./docker_build_push.sh Dockerfile.IMPACTncdENGL --push
   ```

### Adding R or system dependencies

1. Edit `r-packages.txt` or `apt-packages.txt`.
2. Get the updated prerequisite image. If the change is already **pushed**,
   CI has built it — pull and retag (faster, and exactly what CI validated):
   ```bash
   docker pull chriskypri/prerequisite.impactncdengl:main
   docker tag  chriskypri/prerequisite.impactncdengl:main prerequisite.impactncdengl:local
   ```
   For pre-push local iteration, rebuild instead:
   ```bash
   ./docker_build_push.sh Dockerfile.prerequisite.IMPACTncdENGL
   ```
3. Rebuild the **data** image on top of it (the data layer is `FROM` the
   prerequisite, so it must be rebuilt when the prerequisite changes):
   ```bash
   ./docker_build_push.sh Dockerfile.data.IMPACTncdENGL   # local :local
   # or: ./build_push_data.sh                             # versioned + :latest, pushed to Hub
   ```
4. Rebuild the model image:
   ```bash
   ./docker_build_push.sh Dockerfile.IMPACTncdENGL
   ```

---

## 🏷 Project details

| Property | Value | Source of truth |
|---|---|---|
| Base image | `rocker/r-ver:4.6.0` | `Dockerfile.prerequisite.IMPACTncdENGL` line 1 |
| R version | 4.6.0 | implied by base image |
| CRAN snapshot date | see first line of `r-packages.txt` (currently **2026-06-22**) | `r-packages.txt` |
| Package manager | [Posit Package Manager](https://packagemanager.posit.co/) | — |
| Docker Hub | [chriskypri/impactncdengl](https://hub.docker.com/r/chriskypri/impactncdengl) | — |
| Supported platforms | Windows 10/11 (incl. PowerShell-in-WSL), macOS, Linux (Ubuntu / Debian / Fedora / CentOS / Rocky) | — |

> The "source of truth" column is intentional: pinning version numbers in this README directly invites drift. If you change R or the snapshot date, update those files — this table reads from them.
