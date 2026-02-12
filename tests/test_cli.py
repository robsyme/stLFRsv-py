import subprocess
import sys


def test_cli_help():
    result = subprocess.run(
        [sys.executable, "-m", "stlfrsv", "--help"],
        capture_output=True, text=True,
    )
    assert result.returncode == 0
    assert "--bam" in result.stdout
    assert "--output" in result.stdout


def test_cli_missing_required_args():
    result = subprocess.run(
        [sys.executable, "-m", "stlfrsv"],
        capture_output=True, text=True,
    )
    assert result.returncode != 0
