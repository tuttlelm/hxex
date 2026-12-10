# Installing hxex

*hxex* runs on Windows, macOS, and Linux. You do not need to know Python or install it yourself:
the steps below install everything *hxex* needs, including its own copy of Python, in a place of
its own, without changing anything else on your computer.

You need an internet connection and about 2 GB of free disk space (several GB more for the
NVIDIA graphics card versions in step 3). Installing takes a few minutes, mostly downloading.

## Step 1: open a terminal

*hxex* is installed from a terminal. Open one as described for your computer:

- **Windows**: open the Start menu, type `PowerShell`, and click **Windows PowerShell**.
- **macOS**: press Cmd + Space, type `Terminal`, and press Enter.
- **Linux**: open the **Terminal** application (often Ctrl + Alt + T).

In the steps below, copy each command, paste it into the terminal, and press Enter.

## Step 2: install uv

[uv](https://docs.astral.sh/uv/) is a free installer for Python programs. It downloads *hxex*
and everything it needs.

**Windows** (in PowerShell):

```powershell
powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"
```

**macOS and Linux**:

```bash
curl -LsSf https://astral.sh/uv/install.sh | sh
```

When it has finished, **close the terminal and open a new one**, so that it finds the new
program.

## Step 3: install hxex

These commands will install the `hxex` command and the *hxex* interface (see
[The *hxex* window](gui.md)). Run the one for your computer. An NVIDIA graphics card makes fits
faster, but this requires the larger version of PyTorch that supports GPU computation.

**Windows without an NVIDIA graphics card, or macOS** (a few hundred MB):

```bash
uv tool install "hxex[gui] @ https://github.com/tuttlelm/hxex/archive/refs/heads/main.zip"
```

**Windows with an NVIDIA graphics card** (several GB):

```powershell
uv tool install "hxex[gui] @ https://github.com/tuttlelm/hxex/archive/refs/heads/main.zip" --index https://download.pytorch.org/whl/cu126 --index-strategy unsafe-best-match
```

**Linux with an NVIDIA graphics card** (several GB):

```bash
uv tool install "hxex[gui] @ https://github.com/tuttlelm/hxex/archive/refs/heads/main.zip"
```

**Linux without an NVIDIA graphics card** (a few hundred MB):

```bash
uv tool install "hxex[gui] @ https://github.com/tuttlelm/hxex/archive/refs/heads/main.zip" --index https://download.pytorch.org/whl/cpu --index-strategy unsafe-best-match
```

Most of the download is PyTorch. If the terminal says `Downloading cpython-3...`, that is uv
fetching *hxex*'s own copy of Python: it does not change any Python you already have. The
terminal lists what it installs and ends with `Installed 2 executables: hxex, hxex-gui`.

*hxex* performs fits on the graphics card whenever its PyTorch can use one (the default,
`device = "auto"` under `[run.fit.backend]` in the project file). To see which it will use,
run `hxex check hxex.toml` in a project folder: its `fits on` line names the card or the CPU,
and the PyTorch it found. If that line ends `which has no CUDA`, the PyTorch cannot use a
card: install again with the NVIDIA command for your system. Graphics cards on macOS are not
currently supported.

## Step 4: make the `hxex` command available

```bash
uv tool update-shell
```

Close the terminal and open a new one, then check that *hxex* answers:

```bash
hxex --version
```

It prints `hxex`, its version number, and the code version it was built from, for example
`hxex 0.0.1.dev1 (3ed39ac, 2026-11-02)`: give that line when you report results or a problem.
If it says the command is not found (in PowerShell: `hxex : The term 'hxex' is not recognized
as the name of a cmdlet, function, script file, or operable program`), close and reopen the
terminal once more; if that does not help, run step 4 again.

To open the *hxex* interface, type `hxex gui` (or make a shortcut in step 5).

## Step 5 (optional): a shortcut to the interface

So that you can open the interface without typing a command, paste the block for your system
into the terminal and press Enter. Each makes the shortcut and gives it the *hxex* logo.

- **Windows** (in PowerShell): an **hxex** icon appears on your desktop; double-click it.

  ```powershell
  $icons = Join-Path (uv tool dir) "hxex\Lib\site-packages\hxex\gui\icons"
  $shell = New-Object -ComObject WScript.Shell
  $link = $shell.CreateShortcut((Join-Path ([Environment]::GetFolderPath("Desktop")) "hxex.lnk"))
  $link.TargetPath = Join-Path (uv tool dir --bin) "hxex-gui.exe"
  $link.WorkingDirectory = [Environment]::GetFolderPath("MyDocuments")
  $link.IconLocation = Join-Path $icons "hxex_icon_dark.ico"
  $link.Save()
  ```

  The icon's letters are pale, for a dark desktop background; for a light one, change
  `hxex_icon_dark.ico` to `hxex_icon.ico` and run the block again. To remove the shortcut,
  delete the icon from the desktop.

- **Linux**: **hxex** appears among your applications (search for it as for any other
  program); from there you can add it to your dock or favourites.

  ```bash
  icons=$(echo "$(uv tool dir)"/hxex/lib/python3.*/site-packages/hxex/gui/icons)
  mkdir -p ~/.local/share/applications
  cat > ~/.local/share/applications/hxex.desktop <<EOF
  [Desktop Entry]
  Type=Application
  Name=hxex
  Comment=Fit HDX-MS spectra
  Exec="$(uv tool dir --bin)/hxex-gui"
  Icon=$icons/hxex_logo_dark.svg
  Terminal=false
  Categories=Science;
  EOF
  ```

  The logo's letters are pale, for a dark menu; for a light one, change `hxex_logo_dark.svg` to
  `hxex_logo.svg` and run the block again. To remove it, delete the file
  `~/.local/share/applications/hxex.desktop`.

- **macOS**: an **hxex** application appears in the `Applications` folder of your home folder;
  double-click it, or drag it to the Dock.

  ```bash
  icons=$(echo "$(uv tool dir)"/hxex/lib/python3.*/site-packages/hxex/gui/icons)
  mkdir -p ~/Applications
  osacompile -o ~/Applications/hxex.app -e "do shell script \"'$(uv tool dir --bin)/hxex-gui' > /dev/null 2>&1 &\""
  osascript -l JavaScript -e "ObjC.import('AppKit'); \$.NSWorkspace.sharedWorkspace.setIconForFileOptions(\$.NSImage.alloc.initWithContentsOfFile('$icons/hxex_icon.ico'), '$HOME/Applications/hxex.app', 0)"
  ```

  The icon's letters are dark, for a light background; for pale ones, change `hxex_icon.ico`
  to `hxex_icon_dark.ico` and run the block again. To remove it, move `hxex` from that
  `Applications` folder to the Bin.

## Updating hxex

To install the latest version, run the command for your computer (a shortcut made in step 5
keeps working):

**Windows without an NVIDIA graphics card, or macOS**:

```bash
uv tool install "hxex[gui] @ https://github.com/tuttlelm/hxex/archive/refs/heads/main.zip" --reinstall --refresh
```

**Windows with an NVIDIA graphics card**:

```powershell
uv tool install "hxex[gui] @ https://github.com/tuttlelm/hxex/archive/refs/heads/main.zip" --index https://download.pytorch.org/whl/cu126 --index-strategy unsafe-best-match --reinstall --refresh
```

**Linux with an NVIDIA graphics card**:

```bash
uv tool install "hxex[gui] @ https://github.com/tuttlelm/hxex/archive/refs/heads/main.zip" --reinstall --refresh
```

**Linux without an NVIDIA graphics card**:

```bash
uv tool install "hxex[gui] @ https://github.com/tuttlelm/hxex/archive/refs/heads/main.zip" --index https://download.pytorch.org/whl/cpu --index-strategy unsafe-best-match --reinstall --refresh
```

`hxex --version` shows the version you have. *hxex* is still in development: note the version
you used for each analysis.

## Removing hxex

```bash
uv tool uninstall hxex
```

If you made a shortcut in step 5, remove it as that step says.

## Reading Thermo .raw files

Thermo `.raw` files can be read directly, but this needs extra software from Thermo and
Microsoft (see [Input formats](inputs.md#thermo-raw-files)). The alternative is to convert the
files to mzML first, with the free
[ThermoRawFileParser](https://github.com/compomics/ThermoRawFileParser), and read the mzML
files. Converted files lose the resolving power the instrument recorded for each scan. The
picking window does not depend on it (see [The picking window](picking-window.md)); `hxex check`
shows it, and the overlapping-ion check of fragment ions uses it to widen a fragment's reach.

Next: [Your first project](first-project.md).
