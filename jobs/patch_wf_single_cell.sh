#!/bin/bash
# Patch Nextflow's copy of epi2me-labs/wf-single-cell v3.3.4 so the
# cat_tags_by_chrom process can't fail with exit 141 (SIGPIPE).
#
# Run once on a login node (no sbatch), and again after any
# `nextflow drop`/`nextflow pull` of the pipeline:
#   bash jobs/patch_wf_single_cell.sh
#
# The bug: the pipeline runs every task with `bash -euo pipefail`, and
# cat_tags_by_chrom starts with
#   first_file=$(ls tags/*.tsv.zst | head -n1)
# With hundreds of tag files (615 for pool 149), `head` exits after the first
# line while `ls` is still writing, `ls` gets SIGPIPE (141), and pipefail
# fails the task before it does any work. Resubmitting doesn't help: the
# race is lost nearly every time. `find ... -print -quit` stops at the first
# match itself, with no pipe. Upstream v3.3.4 (latest) and master both still
# have the `ls | head` line.
#
# The patch is applied to the existing checkout under ~/.nextflow/assets
# rather than to a separate clone, so the pipeline's path (and the hash of
# its bin/ scripts) stays the same and -resume keeps every finished task.
# Only cat_tags_by_chrom and the tasks after it rerun.
#
# This uncommitted edit doesn't trip Nextflow's "contains uncommitted
# changes" check: with `-revision v3.3.4` and the checkout already on tag
# v3.3.4, Nextflow's AssetManager.checkout() returns before that check (it
# only runs when switching revisions). It would trip `nextflow pull` and
# -latest, which aren't used here.

set -euo pipefail

ASSET_DIR="${NXF_HOME:-${HOME}/.nextflow}/assets/epi2me-labs/wf-single-cell"
TARGET="${ASSET_DIR}/modules/local/common.nf"
REVISION="v3.3.4"

# Literal text of the Nextflow source (\$ is how the .nf file escapes $).
export OLD_LINE='first_file=\$(ls tags/*.tsv.zst | head -n1)'
export NEW_LINE="first_file=\\\$(find tags -name '*.tsv.zst' -print -quit)"

if [[ ! -f "${TARGET}" ]]; then
  echo "ERROR: ${TARGET} not found. Pull the pipeline first:" >&2
  echo "  module load nextflow/25.10.3" >&2
  echo "  nextflow pull epi2me-labs/wf-single-cell -r ${REVISION}" >&2
  exit 1
fi

# The patch was written against v3.3.4; refuse to touch any other version.
HEAD_TAG=$(git -C "${ASSET_DIR}" describe --tags --exact-match HEAD 2>/dev/null || true)
if [[ "${HEAD_TAG}" != "${REVISION}" ]]; then
  echo "ERROR: ${ASSET_DIR} is at '${HEAD_TAG:-unknown}', not ${REVISION}." >&2
  echo "  nextflow drop -f epi2me-labs/wf-single-cell" >&2
  echo "  nextflow pull epi2me-labs/wf-single-cell -r ${REVISION}" >&2
  exit 1
fi

if grep -qF -- "${NEW_LINE}" "${TARGET}"; then
  echo "Already patched: ${TARGET}"
  exit 0
fi

N_OLD=$(grep -cF -- "${OLD_LINE}" "${TARGET}" || true)
if [[ "${N_OLD}" -ne 1 ]]; then
  echo "ERROR: expected the original line exactly once in ${TARGET}, found ${N_OLD}:" >&2
  echo "  ${OLD_LINE}" >&2
  exit 1
fi

# Literal (not regex) replacement; ENVIRON avoids awk's backslash processing.
# Keeps the file's missing final newline as is, so the diff is just the one line.
if [[ -n "$(tail -c 1 "${TARGET}")" ]]; then export FINAL_NL=0; else export FINAL_NL=1; fi
TMP=$(mktemp)
awk '{
  i = index($0, ENVIRON["OLD_LINE"])
  if (i) $0 = substr($0, 1, i - 1) ENVIRON["NEW_LINE"] substr($0, i + length(ENVIRON["OLD_LINE"]))
  if (NR > 1) printf "\n"
  printf "%s", $0
}
END { if (ENVIRON["FINAL_NL"] == 1) printf "\n" }' "${TARGET}" > "${TMP}"
# cat (not mv) keeps the file's own permissions, so git sees only the edit.
cat "${TMP}" > "${TARGET}"
rm -f "${TMP}"

grep -qF -- "${NEW_LINE}" "${TARGET}" || { echo "ERROR: patch did not apply" >&2; exit 1; }

echo "Patched ${TARGET}:"
git -C "${ASSET_DIR}" --no-pager diff -- modules/local/common.nf
