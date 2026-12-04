#!/usr/bin/env bash
# publish.sh -- release/<VERSION>을 Hugging Face에 올리고 웹 사이트(GitHub Pages)를 갱신한다.
#   bash pipeline/publish.sh
#   REMOVE=v0.1-preview bash pipeline/publish.sh          # HF에서 지울 폴더가 있으면
#   VERSION=v0.1 SITE_REPO=~/OpenPhageome_repo bash pipeline/publish.sh
# 단계: release가 최신인지 확인 → HF에 <VERSION>/ 와 dataset card → (REMOVE 폴더 삭제) → make site → 사이트 저장소 docs/ → push
# bash로 따로 실행되므로 중간에 멈춰도 터미널은 닫히지 않는다.
set -euo pipefail
VERSION=${VERSION:-v0.1}
HF_REPO=${HF_REPO:-CSBL-at-Korea-University/OpenPhageome}
SITE_REPO=${SITE_REPO:-$HOME/OpenPhageome_repo}
REMOVE=${REMOVE:-}
ROOT=$(cd "$(dirname "$0")/.." && pwd)
REL=$ROOT/release/$VERSION
cd "$ROOT"

[ -f "$REL/summary.json" ] || { echo "release가 없습니다: $REL"; exit 1; }
[ "$(make -n release | grep -c python3 || true)" -eq 0 ] || { echo "release가 최신이 아닙니다. make release를 먼저 실행하세요."; exit 1; }
command -v hf >/dev/null || { echo "hf CLI가 없습니다 (pip install huggingface_hub)"; exit 1; }
[ -d "$SITE_REPO/.git" ] || { echo "사이트 저장소가 없습니다: $SITE_REPO"; exit 1; }
# 폴더 삭제에 쓸 python: hf CLI를 설치한 python(셔뱅)을 먼저, 없으면 python3. 업로드 전에 확인해 둔다.
HFPY=""
if [ -n "$REMOVE" ]; then
  SHEBANG=$(head -1 "$(command -v hf)" 2>/dev/null | sed -n 's/^#!//p' || true)
  for cand in "$SHEBANG" python3; do
    if [ -n "$cand" ] && $cand -c "import huggingface_hub" 2>/dev/null; then HFPY=$cand; break; fi
  done
  [ -n "$HFPY" ] || { echo "huggingface_hub를 쓸 수 있는 python이 없습니다: pip install huggingface_hub 후 다시 실행"; exit 1; }
fi

echo "== 1/4 Hugging Face: $VERSION/ 와 dataset card"
hf upload "$HF_REPO" "$REL" "$VERSION" --repo-type dataset --exclude hf_dataset_card.md --commit-message "OpenPhageome $VERSION"
hf upload "$HF_REPO" "$REL/hf_dataset_card.md" README.md --repo-type dataset --commit-message "Dataset card for $VERSION"
for f in complete/genomes.parquet complete/sequences.parquet all/record_index.parquet summary.json; do
  echo "   $f $(curl -sIL "https://huggingface.co/datasets/$HF_REPO/resolve/main/$VERSION/$f" | grep -i '^HTTP' | tail -1)"
done

if [ -n "$REMOVE" ]; then
  echo "== 2/4 Hugging Face: $REMOVE/ 삭제"
  $HFPY - "$HF_REPO" "$REMOVE" <<'E'
import sys
from huggingface_hub import HfApi
repo, folder = sys.argv[1], sys.argv[2].rstrip("/")
api = HfApi()
files = [f for f in api.list_repo_files(repo, repo_type="dataset") if f.startswith(folder + "/")]
if files:
    api.delete_folder(folder, repo_id=repo, repo_type="dataset", commit_message=f"Remove {folder}")
    print(f"   removed {folder}/ ({len(files)} files)")
else:
    print(f"   {folder}/ is not in the repository; nothing to remove")
E
else
  echo "== 2/4 지울 HF 폴더 없음 (REMOVE 미지정)"
fi

echo "== 3/4 사이트 만들기"
make site VERSION="$VERSION" HF_REPO="$HF_REPO"

echo "== 4/4 GitHub Pages: $SITE_REPO"
cp -r Makefile pipeline site licenses LICENSE "$SITE_REPO"/
rm -rf "$SITE_REPO/pipeline/__pycache__" "$SITE_REPO/site/subsets.json"
mkdir -p "$SITE_REPO/docs"
rm -f "$SITE_REPO/docs/subsets.json"
cp -r site_build/. "$SITE_REPO/docs/"
cd "$SITE_REPO"
git add -A
if git diff --cached --quiet; then
  echo "   바뀐 파일 없음: commit 생략"
else
  git commit -q -m "OpenPhageome $VERSION: data and site update"
  git log --oneline -1
fi
git push
echo "== 완료. 1~2분 뒤 https://songwon03.github.io/OpenPhageome/ 를 강력 새로고침(Ctrl+Shift+R)하세요."
