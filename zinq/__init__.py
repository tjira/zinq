"""Thin launcher that runs the bundled native zinq executable with the command-line arguments."""

import os, platform, signal, sys, subprocess

# EXIT CODES OF A PROCESS KILLED BY AN ILLEGAL INSTRUCTION ON POSIX SYSTEMS AND ON WINDOWS
ILLEGAL_INSTRUCTION_CODES = (-signal.SIGILL, 0xC000001D)

# RELEASE PAGE PROVIDING THE BUILDS FOR PROCESSORS WITHOUT THE X86-64-V3 EXTENSIONS
RELEASES_URL = "https://github.com/tjira/zinq/releases/latest"


def _get_binary_path():
    """Returns the path of the native executable bundled inside the package."""
    suffix = ".exe" if platform.system() == "Windows" else ""

    return os.path.join(os.path.dirname(__file__), "bin", "zinq" + suffix)


def main():
    """Runs the native executable and explains a crash caused by missing AVX2 and FMA support of an older x86_64 processor."""
    code = subprocess.call([_get_binary_path()] + sys.argv[1:])

    if code in ILLEGAL_INSTRUCTION_CODES and platform.machine().lower() in ("x86_64", "amd64"):
        message = "THE PROCESSOR DOES NOT SUPPORT THE 'x86-64-v3' INSTRUCTIONS (AVX2, FMA) THIS BUILD REQUIRES"

        print(f"\n{message}, USE THE 'baseline' BUILD FROM '{RELEASES_URL}'", file=sys.stderr)

    sys.exit(code)
