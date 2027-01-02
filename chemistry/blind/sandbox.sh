#!/usr/bin/env bash
# sandbox.sh WORKDIR PYTHON_ENV PROMPT. Grok sees its own login folder, WORKDIR and a
# read-only Python. Commands it runs have no internet.
set -euo pipefail
work=$(realpath "$1") python=$(realpath "$2") prompt=$(realpath "$3")
exec bwrap --unshare-pid --unshare-ipc --new-session --die-with-parent --clearenv \
  --ro-bind /usr /usr --symlink usr/bin /bin --symlink usr/sbin /sbin --symlink usr/lib /lib --symlink usr/lib64 /lib64 \
  --ro-bind /etc /etc --ro-bind-try /run/systemd/resolve /run/systemd/resolve --proc /proc --dev /dev --tmpfs /tmp --tmpfs /home \
  --bind "$HOME/.grok" "$HOME/.grok" --ro-bind "$python" /var/python --bind "$work" /work --ro-bind "$prompt" /var/prompt.txt \
  --setenv HOME "$HOME" --setenv PATH /usr/local/bin:/usr/bin:/bin --setenv LANG C.UTF-8 --setenv TERM dumb --chdir /work \
  grok --model grok-4.7 --prompt-file /var/prompt.txt --always-approve --no-memory --no-subagents --disable-web-search --sandbox strict
