#!/usr/bin/env bash
# Build both environments and US-align inside this folder. Needs Python 3.12, git, g++ and internet access.
set -euo pipefail
umask 077
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
for d in .venv-chem .venv-struct build; do [[ ! -e $d ]] || { echo "$d already exists" >&2; exit 2; }; done
echo "cbe2f0c85b72fa55b2a1f6f59344099124de5b283267be31561bebfebee5ebbe  vendor/klara_verify-0.1.1-py3-none-any.whl" | sha256sum -c
pip=(-I -m pip --disable-pip-version-check --no-cache-dir)
mkdir -p build/bin build/dockq wheels
for e in chem struct; do
  python3.12 -m venv ".venv-$e"
  ".venv-$e/bin/python" "${pip[@]}" install -q --only-binary :all: --require-hashes -r "locks/$e.txt"
  ".venv-$e/bin/python" "${pip[@]}" install -q --no-index --no-deps vendor/klara_verify-0.1.1-py3-none-any.whl
done
curl -sfL -o build/dockq/dockq-2.1.3.tar.gz "$(curl -sf https://pypi.org/pypi/DockQ/2.1.3/json |
  python3.12 -I -c 'import json,sys; print(json.load(sys.stdin)["urls"][0]["url"])')"
(cd build/dockq && sha256sum -c ../../locks/dockq-source.sha256)
.venv-struct/bin/python "${pip[@]}" install -q --no-index --no-deps --no-build-isolation build/dockq/dockq-2.1.3.tar.gz
git init -q build/USalign
git -C build/USalign fetch -q --depth 1 https://github.com/pylelab/USalign 177cc8a2bbd3e2a6e9c5faaaa4ff5dfa1e6048f7
git -C build/USalign checkout -q FETCH_HEAD
(cd build/USalign && g++ -O3 -ffast-math -static -o ../bin/USalign USalign.cpp -lm)
echo "US-align build: $(sha256sum build/bin/USalign | cut -d' ' -f1)"
echo "If that differs from fixtures/scores.json, review it, then run: .venv-struct/bin/python -I -B tools/build_fixtures.py struct"
