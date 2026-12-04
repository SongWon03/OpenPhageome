# OpenPhageome pipeline
#   make release        step2 → step3 → step4 → step5 → release/$(VERSION)  (기본)
#   make docs           release의 문서만 다시 쓰기 (README, LICENSE, SOURCES, dataset card)
#   bash pipeline/publish.sh   Hugging Face 업로드 + 웹 사이트 갱신 (REMOVE=<HF 폴더>로 옛 폴더 삭제)
#   make extract NAME=microviricetes WHERE="class = 'Microviricetes'"   complete 세트에서 조건으로 뽑기
#   make serve          웹 페이지를 서버에서 띄워 보기 (PORT=8000)
#   make site           GitHub Pages용 site_build/ (DATA_URL, RELEASE_REF 지정)
#   make step3 / step4 / step5   그 step까지만
#   make status         각 step 결과가 있는지
#   make -n release     실행하지 않고 무엇이 돌지 보기
# 입력이 바뀐 step만 다시 돈다 (raw의 SHA256SUMS, 스크립트, 앞 step 결과의 수정 시각 기준).
#   결과가 달라지지 않는 수정(주석 등) 뒤에 다시 돌리고 싶지 않으면:  make -t step5   (결과 파일의 시각만 갱신)
#
#   STEP 1 원본 받기·고정   : raw/<source>/        (step1_download.sh, step1_snapshot.py, step1_ncbi_refresh.py)
#   STEP 2 소스별 정리      : step2/<source>.*     host Archaea·비세균 계통 제외, host 칸, taxdump 분류
#   STEP 3 병합·완전 중복   : step3/               같은 서열(양 strand) 하나로, ACGT 외 문자는 개수 표기
#   STEP 4 complete 판정    : step4/               소스 metadata 기준 complete + 세균 바이러스 근거 → complete 세트 (CheckV 재실행 없음)
#   STEP 5 99% 묶기·회전·ID : step5/               complete 세트만: MMseqs2 99% + minimap2 원형 회전, opg ID (registry/ 유지)
#   STEP 6 공개 파일        : release/$(VERSION)/  all/ (전체 DB) + complete/ (웹·학습용) + README·LICENSE·SOURCES
#   추출                    : exports/$(VERSION)/<NAME>/   opg_export.py (웹의 조건문과 같은 문장)
#
# 도구 경로를 바꿀 때:  make release MMSEQS=~/anaconda3/envs/mmseqs2/bin/mmseqs MINIMAP2=~/anaconda3/envs/mmseqs2/bin/minimap2

# 레시피 줄은 탭 대신 '> '로 시작 (복사·붙여넣기로 탭이 공백이 되어도 깨지지 않게)
.RECIPEPREFIX := >

THREADS  ?= 40
PY       ?= python3
P        := pipeline
VERSION  ?= v0.1
DATA_LICENSE ?= CC-BY-4.0
HF_REPO  ?= CSBL-at-Korea-University/OpenPhageome
MMSEQS   ?= mmseqs
MINIMAP2 ?= minimap2
export THREADS

STEP2_SOURCES := ncbi opengenome2 mgv gpd phagescope
STEP2_OUT     := $(foreach s,$(STEP2_SOURCES),step2/$(s).ledger.tsv)

.PHONY: all release docs step2 step3 step4 step5 extract serve site clean-step3 status
all: release

# ── STEP 1 보충: 분류를 찾을 수 없는(지워진 taxId) NCBI 레코드만 현재 lineage 다시 받기 ──
#    datasets가 필요: conda activate ncbi_datasets
# raw는 한 번 만들면 고정: 없을 때만 만든다 (| 뒤는 순서만 보장, 시각 비교 안 함)
raw/ncbi_refresh/SHA256SUMS: | raw/ncbi_virus/SHA256SUMS raw/ncbi_taxonomy/SHA256SUMS
> @command -v datasets >/dev/null || { echo "datasets 없음: conda activate ncbi_datasets 후 다시 실행"; false; }
> $(PY) $(P)/step1_ncbi_refresh.py --raw raw/ncbi_virus --taxdump raw/ncbi_taxonomy --out raw/ncbi_refresh

# ── STEP 2 ───────────────────────────────────────────────────────────────
step2: $(STEP2_OUT)

step2/ncbi.ledger.tsv: raw/ncbi_virus/SHA256SUMS raw/ncbi_taxonomy/SHA256SUMS raw/ncbi_refresh/SHA256SUMS \
                       $(P)/step2_ncbi.py $(P)/common.py
> @mkdir -p step2
> $(PY) $(P)/step2_ncbi.py --raw raw/ncbi_virus --taxdump raw/ncbi_taxonomy --refresh raw/ncbi_refresh --out step2 \
>     --threads $(THREADS) > step2/ncbi.log 2>&1 || (tail -20 step2/ncbi.log; false)
> @tail -c 600 step2/ncbi.summary.json

step2/opengenome2.ledger.tsv: raw/opengenome2/SHA256SUMS $(P)/step2_opengenome2.py $(P)/common.py
> @mkdir -p step2
> $(PY) $(P)/step2_opengenome2.py --raw raw/opengenome2 --out step2 --threads $(THREADS) \
>     > step2/opengenome2.log 2>&1 || (tail -20 step2/opengenome2.log; false)
> @tail -c 900 step2/opengenome2.summary.json

step2/mgv.ledger.tsv: raw/mgv/SHA256SUMS $(P)/step2_mgv.py $(P)/common.py
> @mkdir -p step2
> $(PY) $(P)/step2_mgv.py --raw raw/mgv --out step2 --threads $(THREADS) \
>     > step2/mgv.log 2>&1 || (tail -20 step2/mgv.log; false)
> @tail -c 900 step2/mgv.summary.json

step2/gpd.ledger.tsv: raw/gpd/SHA256SUMS $(P)/step2_gpd.py $(P)/common.py
> @mkdir -p step2
> $(PY) $(P)/step2_gpd.py --raw raw/gpd --out step2 --threads $(THREADS) \
>     > step2/gpd.log 2>&1 || (tail -20 step2/gpd.log; false)
> @tail -c 900 step2/gpd.summary.json

step2/phagescope.ledger.tsv: raw/phagescope/SHA256SUMS raw/ncbi_taxonomy/SHA256SUMS $(P)/step2_phagescope.py $(P)/common.py
> @mkdir -p step2
> $(PY) $(P)/step2_phagescope.py --raw raw/phagescope --taxdump raw/ncbi_taxonomy --out step2 --threads $(THREADS) \
>     > step2/phagescope.log 2>&1 || (tail -20 step2/phagescope.log; false)
> @tail -c 1200 step2/phagescope.summary.json

# ── STEP 3 ───────────────────────────────────────────────────────────────
step3: step3/members.tsv

step3/members.tsv: $(STEP2_OUT) $(P)/step3_merge.py $(P)/common.py
> @mkdir -p step3
> $(PY) $(P)/step3_merge.py --step2 step2 --out step3 --threads $(THREADS) \
>     > step3/merge.log 2>&1 || (tail -20 step3/merge.log; false)
> @cat step3/summary.json

# ── STEP 4 ───────────────────────────────────────────────────────────────
step4: step4/unique_complete.tsv

step4/unique_complete.tsv: step3/members.tsv $(P)/step4_complete.py $(P)/common.py
> @mkdir -p step4
> $(PY) $(P)/step4_complete.py --step2 step2 --step3 step3 --out step4 --threads $(THREADS) \
>     > step4/complete.log 2>&1 || (tail -20 step4/complete.log; false)
> @head -c 2500 step4/summary.json; echo

# ── STEP 5 ───────────────────────────────────────────────────────────────
#    registry/opg_ids.tsv 는 릴리스를 넘어 ID를 유지하는 파일: 지우지 말 것
step5: step5/genomes.tsv

step5/genomes.tsv: step4/unique_complete.tsv $(P)/step5_cluster.py $(P)/common.py
> @command -v $(MMSEQS) >/dev/null || { echo "mmseqs 없음: make ... MMSEQS=<경로>"; false; }
> @command -v $(MINIMAP2) >/dev/null || { echo "minimap2 없음: make ... MINIMAP2=<경로>"; false; }
> @mkdir -p step5
> $(PY) $(P)/step5_cluster.py --step3 step3 --step4 step4 --out step5 --registry registry/opg_ids.tsv \
>     --release $(VERSION) --threads $(THREADS) --mmseqs $(MMSEQS) --minimap2 $(MINIMAP2) \
>     > step5/cluster.log 2>&1 || (tail -20 step5/cluster.log; false)
> @head -c 1500 step5/summary.json; echo

# ── STEP 6 ───────────────────────────────────────────────────────────────
release: release/$(VERSION)/summary.json

release/$(VERSION)/summary.json: step5/genomes.tsv $(P)/step6_release.py $(P)/sources.py $(P)/opg_export.py $(P)/common.py
> @mkdir -p release/$(VERSION)
> $(PY) $(P)/step6_release.py --root . --version $(VERSION) --out release/$(VERSION) --threads $(THREADS) \
>     --data-license "$(DATA_LICENSE)" --hf-repo "$(HF_REPO)" \
>     > release/$(VERSION).log 2>&1 || (tail -20 release/$(VERSION).log; false)
> @cat release/$(VERSION)/summary.json

# 문서만 다시 쓰기 (출처·인용·라이선스 문구만 고쳤을 때): 표·서열 파일은 그대로
#   끝난 뒤 make가 release를 다시 만들지 않게 하려면:  make -t release
docs:
> $(PY) $(P)/step6_release.py --root . --version $(VERSION) --out release/$(VERSION) \
>     --data-license "$(DATA_LICENSE)" --hf-repo "$(HF_REPO)" --docs-only

# ── 추출: complete 세트에서 조건으로 (pip install duckdb) ──────────────────
NAME  ?= subset
WHERE ?=
extract: release/$(VERSION)/summary.json
> $(PY) $(P)/opg_export.py --release release/$(VERSION) --where "$(WHERE)" --out exports/$(VERSION)/$(NAME)

# ── 웹 ──────────────────────────────────────────────────────────────────────
#   make serve                서버에서 바로 띄워 보기 → 노트북에서 ssh -L 8000:localhost:8000 <서버>, http://localhost:8000
#   make site DATA_URL=… RELEASE_REF=…   GitHub Pages에 올릴 site_build/ 만들기
PORT        ?= 8000
DATA_URL    ?= https://huggingface.co/datasets/$(HF_REPO)/resolve/main/$(VERSION)/
RELEASE_REF ?= hf://datasets/$(HF_REPO)/$(VERSION)
DUCKDB_WASM ?= 1.33.1-dev57.0
# site/icons/<이름>.svg (huggingface, github)가 있으면 오른쪽 위 Data·Code 링크의 그림으로 쓴다. 없으면 기본 그림.
comma := ,
empty :=
space := $(empty) $(empty)
ICONS := $(subst $(space),$(comma) ,$(patsubst site/icons/%.svg,\"%\",$(wildcard site/icons/*.svg)))
serve: release/$(VERSION)/summary.json
> $(PY) $(P)/serve_site.py --site site --data release/$(VERSION) --port $(PORT)

site:
> @rm -rf site_build && mkdir -p site_build
> cp site/index.html site/app.js site/style.css site/logo.svg site/training_sets.json LICENSE site_build/
> cp -r site/fonts site_build/fonts
> @if ls site/icons/*.svg >/dev/null 2>&1; then mkdir -p site_build/icons && cp site/icons/*.svg site_build/icons/; fi
> @printf '{\n  "data_url": "%s",\n  "release_ref": "%s",\n  "duckdb_version": "%s",\n  "icons": [%s]\n}\n' \
>     "$(DATA_URL)" "$(RELEASE_REF)" "$(DUCKDB_WASM)" "$(ICONS)" > site_build/config.json
> @cat site_build/config.json

clean-step3:
> rm -rf step3 step4 step5

# 각 step 결과가 있는지 한눈에
status:
> @for f in raw/*/SHA256SUMS $(STEP2_OUT) step3/members.tsv step4/unique_complete.tsv step5/genomes.tsv \
>          release/$(VERSION)/summary.json registry/opg_ids.tsv; do \
>   if [ -e $$f ]; then echo "  done  $$f"; else echo "  todo  $$f"; fi; done
