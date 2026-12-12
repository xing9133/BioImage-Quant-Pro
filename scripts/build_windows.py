"""Build and verify a standalone Windows portable distribution."""
import hashlib
import json
import os
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def run(*args):
    subprocess.run([str(a) for a in args], cwd=ROOT, check=True)


def tkinter_runtime():
    """Return Tcl/Tk DLLs and search directories for the active Python."""
    base = Path(sys.base_prefix)
    candidates = (base / "DLLs", base / "Library" / "bin", base / "bin")
    dlls = {}
    for name in ("tcl86t.dll", "tk86t.dll"):
        match = next((directory / name for directory in candidates
                      if (directory / name).is_file()), None)
        if match is None:
            raise SystemExit(
                f"Cannot package Tkinter: {name} was not found under {base}. "
                "Install/use a Python distribution with Tcl/Tk support."
            )
        dlls[name] = match
    return dlls, [directory for directory in candidates if directory.is_dir()]


def main():
    if sys.platform != "win32":
        raise SystemExit("Run this builder on Windows.")
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S-%f")
    output = ROOT / "dist" / stamp
    output.mkdir(parents=True)
    tk_dlls, tk_dirs = tkinter_runtime()
    run(sys.executable, ROOT / "scripts/build_icon.py")
    command = [sys.executable, "-m", "PyInstaller", "--noconfirm", "--clean",
               "--onedir", "--windowed", "--name", "BioImageQuantPro",
               "--icon", ROOT / "app.ico", "--distpath", output,
               "--workpath", ROOT / "build" / stamp,
               "--specpath", ROOT / "build", "--collect-submodules", "skimage",
               "--collect-submodules", "keyring.backends", "--collect-submodules", "jwt",
               "--add-data", str(ROOT / "src/bioimage_quant") + ";bioimage_quant"]
    for name in ("numpy", "scipy", "Pillow", "tifffile", "scikit-image",
                 "opencv-python-headless", "openpyxl", "PyJWT", "keyring"):
        command.extend(["--copy-metadata", name])
    for name, path in tk_dlls.items():
        command.extend(["--add-binary", f"{path};."])
    build_env = os.environ.copy()
    pythonpath = [str(ROOT / "src")]
    if build_env.get("PYTHONPATH"):
        pythonpath.append(build_env["PYTHONPATH"])
    build_env["PYTHONPATH"] = os.pathsep.join(pythonpath)
    build_env["PATH"] = os.pathsep.join(
        [*(str(path) for path in tk_dirs), build_env.get("PATH", "")]
    )
    subprocess.run([str(arg) for arg in (*command, ROOT / "scripts/frozen_entry.py")],
                   cwd=ROOT, env=build_env, check=True)
    package = output / "BioImageQuantPro"
    report = package / "self-test.json"
    result = subprocess.run(
        [str(package / "BioImageQuantPro.exe"), "--self-test", str(report)],
        cwd=package, env=build_env, timeout=180,
    )
    if result.returncode:
        details = report.read_text(encoding="utf-8") if report.exists() else "No self-test report was produced."
        raise RuntimeError(f"Frozen self-test exited with {result.returncode}:\n{details}")
    if json.loads(report.read_text(encoding="utf-8"))["status"] != "pass":
        raise RuntimeError("Frozen self-test failed")
    shutil.copy2(ROOT / "start.bat", package)
    shutil.copy2(ROOT / "packaging/使用说明.txt", package)
    shutil.copy2(ROOT / "docs/使用手册.md", package / "USER-GUIDE-ZH.md")
    run(sys.executable, ROOT / "scripts/collect_notices.py", package / "third-party-notices")
    inventory = subprocess.check_output([sys.executable, "-m", "pip", "list", "--format=json"])
    (package / "dependency-inventory.json").write_bytes(inventory)
    archive = Path(shutil.make_archive(str(output / "BioImageQuantPro-Windows"), "zip",
                                      root_dir=output, base_dir=package.name))
    digest = hashlib.file_digest(archive.open("rb"), "sha256").hexdigest()
    archive.with_suffix(".sha256.txt").write_text(digest + "  " + archive.name + "\n", encoding="ascii")
    # Updated only after successful build and verification.
    (ROOT / "dist/latest.txt").write_text(str(package.relative_to(ROOT)) + "\n", encoding="ascii")
    print(f"\nVerified portable package: {package}\nZIP: {archive}")


if __name__ == "__main__":
    main()
