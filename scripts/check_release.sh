#!/usr/bin/env bash
set -euo pipefail

blocked='\.(rds|rda|RData|csv|tsv|parquet|feather|fst|gz|zip|gpkg|shp|dbf|shx|prj)$'

if git ls-files | grep -E "$blocked"; then
  echo "Blocked data-like file detected in Git index." >&2
  exit 1
fi

if git ls-files | grep -E '(^|/)(data|output|figures)/'; then
  echo "Restricted or generated directory detected in Git index." >&2
  exit 1
fi

if git grep -nE '(checklist_id|observer_cluster|location_cluster).*(=|,).*[0-9]{5,}' -- ':!R/*.R' ':!README.md'; then
  echo "Possible row-level identifier detected outside code/documentation." >&2
  exit 1
fi

echo "Release scan passed: no tracked data or generated outputs."
