set -eu
cd "$(dirname "$0")/submission"
python3 -I -S -B verify.py
python3 -I -S -B replay.py
python3 -S -B controls.py
python3 -I -S -B legacy/verify.py
