#!/usr/bin/env bash
# Usage: ci_seed_companion_env.sh edg|hypr ENVIRONMENT SEED_MANIFEST
#
# Prepares ENVIRONMENT so the companion installer (scripts/setup_edg.jl,
# scripts/setup_hypr.jl) resolves to SEED_MANIFEST's package versions. The
# installer develops and adds with PRESERVE_ALL, so it keeps the versions an
# existing Manifest.toml names; into an empty directory it resolves the newest
# registry versions instead, which the shared depot has not compiled, and every
# CI job then rebuilt ~80-115 dependencies and SpaceAGORA in each companion
# environment (about 15 min apiece). The ownership record is the one the
# installer writes itself (its validate_destination accepts a non-empty
# directory only with a matching record).
set -euo pipefail
name=$1 environment=$2 seed=$3
case "$name" in
  edg) companion=packages/gnc/SpaceAGORAEDG.jl ;;
  hypr) companion=packages/robotics/HYPR.jl ;;
  *) echo "unknown companion: $name" >&2; exit 2 ;;
esac
mkdir -p "$environment"
cp "$seed" "$environment/Manifest.toml"
printf 'companion = "%s"\ncore = "%s"\n' "$(realpath -m "$companion")" "$(realpath .)" \
  > "$environment/.spaceagora-$name-environment.toml"
