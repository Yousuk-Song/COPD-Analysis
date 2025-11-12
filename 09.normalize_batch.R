#!/usr/bin/env Rscript
# =====================================================================
# [Step 0] 실행 전제·입력 규격 점검 스크립트 (환경/리소스/입출력 준비)
#  - 입력 파일 경로 정의 및 존재 여부 확인
#  - R 버전 및 필수 패키지 가용성 확인(미설치 패키지 안내)
#  - 자원 제한(스레드/메모리) 권고값 점검(환경변수 확인, 필요 시 알림)
#  - 출력 디렉터리(out_norm/) 및 하위 qc/ 생성
#  - 이후 단계(정규화/보정)에서 재사용할 공통 로깅 유틸 정의
# =====================================================================

# ---- 사용자/파이프라인 인자 정의 ------------------------------------------------
counts_path <- "counts.tsv"                                  # (입력) 유전자 x 샘플 raw count TSV 경로
meta_path   <- "coldata_fixed_with_fastq_final.csv"          # (입력) 메타데이터 CSV 경로
out_dir     <- "out_norm"                                     # (출력) 산출물 루트 디렉터리

# ---- 로깅 유틸리티 --------------------------------------------------------------
logmsg <- function(...) {                                     # 간단한 타임스탬프 로그 함수 정의
  ts <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[%s] %s\n", ts, sprintf(...)))
}

# ---- R 버전 점검 ---------------------------------------------------------------
required_version <- "4.3.1"                                   # 요구 최소 R 버전
if (getRversion() < required_version) {                        # 현재 R 버전이 요구치 미만이면 종료
  stop(sprintf("R >= %s 필요. 현재: %s", required_version, getRversion()))
} else {
  logmsg("R version OK: %s ≥ %s", getRversion(), required_version)  # 버전 충족 로그
}

# ---- 필수 패키지 가용성 확인 ----------------------------------------------------
required_pkgs <- c(                                           # 분석 단계에서 사용할 패키지 목록
  "DESeq2", "limma", "matrixStats", "data.table",
  "ggplot2", "RColorBrewer", "scales", "cluster"
)

missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, FUN.VALUE = TRUE, quietly = TRUE)]
if (length(missing_pkgs) > 0) {                                # 설치 안 된 패키지가 있으면 안내 후 종료
  msg <- paste0(
    "다음 패키지가 필요합니다: ", paste(missing_pkgs, collapse = ", "),
    "\n예) install.packages('BiocManager'); BiocManager::install(c('",
    paste(missing_pkgs, collapse = "', '"), "'))"
  )
  stop(msg)
} else {
  logmsg("필수 패키지 가용성 확인 완료: %s", paste(required_pkgs, collapse = ", "))
}

# ---- 스레드/BLAS 자원 제한 점검 -------------------------------------------------
# 주의: OMP/BLAS/MKL/BLIS 스레드 제한은 R 시작 전에 export 하는 것이 가장 확실합니다.
# 여기서는 현재 세션의 환경 변수를 읽어 경고/정보를 제공합니다.
env_threads <- c(
  OMP = Sys.getenv("OMP_NUM_THREADS", unset = NA),
  OPENBLAS = Sys.getenv("OPENBLAS_NUM_THREADS", unset = NA),
  MKL = Sys.getenv("MKL_NUM_THREADS", unset = NA),
  BLIS = Sys.getenv("BLIS_NUM_THREADS", unset = NA)
)
logmsg("스레드 환경변수 상태: %s", paste(names(env_threads), env_threads, sep = "=", collapse = " "))

# 권고 스레드 상한(≤8) 확인
to_int <- function(x) suppressWarnings(as.integer(x))          # 문자열을 정수로 안전 변환
thr_vals <- to_int(env_threads)
if (any(!is.na(thr_vals) & thr_vals > 8)) {                    # 8 초과 설정 발견 시 경고
  warning("일부 BLAS/OMP 스레드 상한이 8을 초과합니다. 실행 전 셸에서 export로 제한하세요: ",
          "export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 BLIS_NUM_THREADS=8")
} else {
  logmsg("스레드 상한 OK(≤8) 또는 미설정(미설정 시 기본값 사용).")
}

# ---- 메모리 제한 점검 -----------------------------------------------------------
# 주의: R_MAX_VSIZE는 R 시작 시 반영됩니다(세션 중 설정은 보장되지 않음).
rvsize <- Sys.getenv("R_MAX_VSIZE", unset = NA)                # R 최대 가상 메모리 한도 환경변수 조회
logmsg("R_MAX_VSIZE=%s", ifelse(is.na(rvsize), "unset", rvsize))
if (is.na(rvsize)) {                                           # 미설정이면 권고 안내
  warning("R_MAX_VSIZE가 설정되어 있지 않습니다. 권고: export R_MAX_VSIZE=45G (R 시작 전)")
} else {
  # 단순 검증: 접미 G(기가바이트) 기준 45G 이상 여부를 점검(대략적 확인)
  numeric_g <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", rvsize)))
  if (!is.na(numeric_g) && grepl("[Gg]$", rvsize) && numeric_g < 45) {
    warning("R_MAX_VSIZE가 45G 미만입니다. 대용량 처리 시 메모리 부족 가능.")
  }
}

# ---- CPU/NUMA 바인딩 권고 출력 --------------------------------------------------
# 주의: taskset/numactl은 셸에서 프로세스 실행 시 지정합니다. 여기서는 안내만 제공합니다.
logmsg("권고: taskset -c 0-7 Rscript ...  또는  numactl --cpunodebind=0 --membind=0 Rscript ...")

# ---- 입력 파일 존재 여부 확인 ---------------------------------------------------
if (!file.exists(counts_path)) {                               # counts.tsv 존재 검사
  stop(sprintf("입력 파일이 없습니다: %s", counts_path))
} else {
  logmsg("입력 확인: counts.tsv → %s (size=%.2f MB)",
         normalizePath(counts_path, mustWork = TRUE), file.info(counts_path)$size / 1024^2)
}

if (!file.exists(meta_path)) {                                 # 메타데이터 CSV 존재 검사
  stop(sprintf("입력 파일이 없습니다: %s", meta_path))
} else {
  logmsg("입력 확인: meta.csv → %s (size=%.2f MB)",
         normalizePath(meta_path, mustWork = TRUE), file.info(meta_path)$size / 1024^2)
}

# ---- 출력 디렉터리 생성 ---------------------------------------------------------
if (!dir.exists(out_dir)) {                                    # out_norm 디렉터리 없으면 생성
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  logmsg("출력 경로 생성: %s", normalizePath(out_dir, mustWork = TRUE))
} else {
  logmsg("출력 경로 존재: %s", normalizePath(out_dir, mustWork = TRUE))
}

qc_dir <- file.path(out_dir, "qc")                             # QC 하위 디렉터리 경로 구성
if (!dir.exists(qc_dir)) {                                     # qc 디렉터리 없으면 생성
  dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)
  logmsg("QC 경로 생성: %s", normalizePath(qc_dir, mustWork = TRUE))
} else {
  logmsg("QC 경로 존재: %s", normalizePath(qc_dir, mustWork = TRUE))
}

# ---- 요약 출력 -----------------------------------------------------------------
logmsg("Step 0 준비 완료: 입력/환경/자원/출력 경로 점검을 마쳤습니다.")
logmsg("다음 단계에서 VST 정규화 및 보정 절차를 수행하세요.")






#!/usr/bin/env Rscript
# =====================================================================
# [Step 1] 입력 검증 — 안전 로더 + ID 정규화 + 매칭 + 결측 처리(배치) + 리포트
#  - 안전 로더: 구분자(tab/csv/공백) 자동 감지 및 재시도, 실패 시 명확 에러
#  - ID 정규화: 접두 제거, 비영숫자 '_' 치환, '_r' 꼬리 제거, 대소문자 통일, '_' 압축/트림
#  - 매칭: 정규화된 ID 기준 교집합/불일치/중복 리포트
#  - 무결성: counts NA/Inf/음수 금지, 각 열 합계 > 0
#  - 결측 처리: phase/hospital/gender 중 NA가 있는 샘플은 제외(단, 손실률 > τ_drop 이면 미적용)
#  - 산출물: out_norm/qc/00_input_check.tsv
# =====================================================================
#!/usr/bin/env Rscript
# =====================================================================
# [Step 1] 입력 검증 — 안전 로더 + ID 정규화 + 매칭 + 결측 처리 + 리포트
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
})

# =====================================================================
# 경로/설정
# =====================================================================
counts_path <- "counts.tsv"
meta_path   <- "coldata_fixed_with_fastq_final.csv"
out_dir     <- "out_norm"
qc_dir      <- file.path(out_dir, "qc")
outfile_tsv <- file.path(qc_dir, "00_input_check.tsv")

required_batch_cols <- c("phase", "hospital", "gender")
optional_keep_cols  <- c(
  "basophil_perc","eosinophil_perc","fev1_fvc","gold_severity",
  "lymphocyte_perc","monocyte_perc","neutrophil_perc",
  "airflow_limit","vol_records_json"
)
meta_id_candidates  <- c("key_norm","sample_id","sample","id","SID","rid","aid","sid")

tau_drop <- 0.20   # 배치 NA 제외 허용 비율

# =====================================================================
# 유틸 함수(로그/결측판단 등)
# =====================================================================
logmsg <- function(...) {
  ts <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[%s] %s\n", ts, sprintf(...)))
}

dup_report <- function(v) if (length(v)==0) "" else paste(sort(unique(v)), collapse=",")

is_missing_vec <- function(v) is.na(v) | v == ""

# =====================================================================
# 안전 로더(따옴표 정상 처리) — ★ 패치 적용된 최종본
# =====================================================================

peek_delims <- function(path) {
  ln <- readLines(path, n = 1L, warn = FALSE)
  c(
    tab   = length(strsplit(ln, "\t", fixed = TRUE)[[1]]),
    comma = length(strsplit(ln, "," , fixed = TRUE)[[1]]),
    space = length(strsplit(trimws(gsub("\\s+", " ", ln)), " ", fixed = TRUE)[[1]])
  )
}

# 간단 CSV 진단기: 따옴표 안/밖 콤마를 구분해서 각 라인의 필드 수를 추정
count_fields_csv <- function(lines) {
  n <- length(lines)
  out <- integer(n)
  for (i in seq_len(n)) {
    s <- lines[i]
    in_quote <- FALSE
    fields <- 1L
    j <- 1L
    while (j <= nchar(s)) {
      ch <- substr(s, j, j)
      if (ch == "\"") {
        # 연속 이중따옴표 "" 는 이스케이프된 quote로 간주
        if (j < nchar(s) && substr(s, j+1, j+1) == "\"") {
          j <- j + 2L
          next
        } else {
          in_quote <- !in_quote
        }
      } else if (ch == "," && !in_quote) {
        fields <- fields + 1L
      }
      j <- j + 1L
    }
    out[i] <- fields
  }
  out
}

read_dt_safely <- function(path, what = c("counts","meta"), expect_min_cols = 2L) {
  what <- match.arg(what)
  hints <- try(peek_delims(path), silent = TRUE)
  cat(sprintf("[safe-read] %s delim hint: tab=%s, comma=%s, space=%s\n",
              what, hints["tab"], hints["comma"], hints["space"]))
  
  # 1) TSV (quote 인식 O)
  dt <- try(fread(path, sep="\t", header=TRUE, data.table=TRUE,
                  quote="\"'", na.strings=c("", "NA", "NaN"), encoding="UTF-8"),
            silent=TRUE)
  if (!inherits(dt, "try-error") && ncol(dt) >= expect_min_cols) return(dt)
  
  # 2) CSV (quote 인식 O)
  dt <- try(fread(path, sep=",", header=TRUE, data.table=TRUE,
                  quote="\"'", na.strings=c("", "NA", "NaN"), encoding="UTF-8"),
            silent=TRUE)
  if (!inherits(dt, "try-error") && ncol(dt) >= expect_min_cols) return(dt)
  
  # 3) CSV + fill=TRUE (열 불일치 보정)
  dt <- try(fread(path, sep=",", header=TRUE, data.table=TRUE,
                  quote="\"'", fill=TRUE, na.strings=c("", "NA", "NaN"), encoding="UTF-8"),
            silent=TRUE)
  if (!inherits(dt, "try-error") && ncol(dt) >= expect_min_cols) {
    warning(sprintf("[%s] fread(fill=TRUE)로 불일치 행을 보정했습니다.", what))
    return(dt)
  }
  
  # 4) readr::read_csv 시도 (있으면)
  if (requireNamespace("readr", quietly = TRUE)) {
    dt <- try({
      readr::read_csv(file = path, progress = FALSE, guess_max = 100000,
                      show_col_types = FALSE, na = c("", "NA", "NaN")) |>
        as.data.table()
    }, silent = TRUE)
    if (!inherits(dt, "try-error") && ncol(dt) >= expect_min_cols) return(dt)
  }
  
  # 5) vroom::vroom 시도 (있으면, 대용량/내장 따옴표/개행 강함)
  if (requireNamespace("vroom", quietly = TRUE)) {
    dt <- try({
      vroom::vroom(file = path, delim = ",", altrep = FALSE,
                   na = c("", "NA", "NaN"), progress = FALSE) |>
        as.data.table()
    }, silent = TRUE)
    if (!inherits(dt, "try-error") && ncol(dt) >= expect_min_cols) return(dt)
  }
  
  # 6) 가변 공백 (마지막 보루)
  dt <- try({
    base_dt <- read.table(path, header=TRUE, sep="", quote="\"'",
                          check.names=FALSE, comment.char="", stringsAsFactors=FALSE)
    as.data.table(base_dt)
  }, silent=TRUE)
  if (!inherits(dt, "try-error") && ncol(dt) >= expect_min_cols) return(dt)
  
  # --- 진단: 어디서 깨지는지 라인 스캔해서 문제행 리포트 ---
  message(sprintf("[safe-read] %s: 모든 일반 로더 실패 → 문제행 진단 시작", path))
  head_lines <- readLines(path, n = 2000L, warn = FALSE) # 상위 2000라인만 검사(가속)
  if (length(head_lines) >= 2L) {
    header_fields <- count_fields_csv(head_lines[1])
    line_fields   <- count_fields_csv(head_lines[-1])
    bad_idx <- which(line_fields != header_fields)
    bad_preview <- utils::head(bad_idx, 10)
    diag_tbl <- data.table(
      line_number = bad_preview + 1L,
      fields_in_line = line_fields[bad_preview],
      header_fields  = header_fields,
      line_content   = substr(head_lines[bad_preview + 1L], 1, 200)
    )
    print(diag_tbl)
    stop(sprintf("다열 파싱 실패: %s\n- 위 표의 'line_number' 라인을 확인/수정하세요 (따옴표/콤마 불일치).", path))
  } else {
    stop(sprintf("다열 파싱 실패: %s (파일 크기/헤더를 확인하세요)", path))
  }
}

# =====================================================================
# ID 정규화
# =====================================================================
normalize_id <- function(x) {
  x <- tolower(x)                                           # 대소문자 통일
  x <- sub("^\\d+\\.phase\\d+\\|", "", x)                   # 접두 "n.PhaseN|" 제거
  x <- gsub("(?i)[-_]?r$", "", x, perl=TRUE)                # 끝 "-R"/"_R"/"r" 제거 (대소문자 무시)
  x <- gsub("[^0-9A-Za-z]", "_", x)                         # 비영숫자 → "_"
  x <- gsub("_+", "_", x)                                   # 연속 "_" 압축
  x <- gsub("^_+|_+$", "", x)                               # 앞뒤 "_" 트림
  x
}
detect_meta_id_col <- function(meta_dt, candidates) {
  for (nm in candidates) if (nm %in% names(meta_dt)) return(nm)
  stop("메타에서 샘플 ID 컬럼을 찾을 수 없음.")
}

# =====================================================================
# 출력 폴더 준비
# =====================================================================
if (!dir.exists(out_dir)) dir.create(out_dir, recursive=TRUE)
if (!dir.exists(qc_dir))  dir.create(qc_dir, recursive=TRUE)

# =====================================================================
# counts 로드
# =====================================================================
logmsg("Loading counts: %s", counts_path)
counts_dt <- read_dt_safely(counts_path, "counts")

if (ncol(counts_dt) < 2L)
  stop("counts 파일이 단일 열입니다. 구분자 또는 헤더 오류.")

gene_col       <- names(counts_dt)[1]
sample_cols_raw <- setdiff(names(counts_dt), gene_col)

# 숫자 무결성 검사
counts_mat_chk <- suppressWarnings(as.matrix(counts_dt[, ..sample_cols_raw]))
storage.mode(counts_mat_chk) <- "double"

if (any(!is.finite(counts_mat_chk))) stop("counts에 NA/Inf 존재")
if (any(counts_mat_chk < 0))        stop("counts에 음수 존재")
if (any(colSums(counts_mat_chk) <= 0))
  stop("라이브러리 합계 0 이하 샘플 존재")

# =====================================================================
# meta 로드
# =====================================================================
logmsg("Loading meta: %s", meta_path)
meta_dt <- read_dt_safely(meta_path, "meta")

meta_id_col <- detect_meta_id_col(meta_dt, meta_id_candidates)
meta_dt[, id_raw := as.character(get(meta_id_col))]

# =====================================================================
# ID 정규화 및 매칭
# =====================================================================
samples_counts_norm <- normalize_id(sample_cols_raw)
samples_meta_norm   <- normalize_id(meta_dt$id_raw)

meta_dt[, id_norm := samples_meta_norm]

intersect_norm <- intersect(samples_counts_norm, samples_meta_norm)
only_in_counts <- setdiff(samples_counts_norm, samples_meta_norm)
only_in_meta   <- setdiff(samples_meta_norm,   samples_counts_norm)

dup_counts_raw  <- sample_cols_raw[duplicated(sample_cols_raw)]
dup_meta_raw    <- meta_dt$id_raw[duplicated(meta_dt$id_raw)]
dup_counts_norm <- samples_counts_norm[duplicated(samples_counts_norm)]
dup_meta_norm   <- samples_meta_norm[duplicated(samples_meta_norm)]

logmsg("Matched=%d | counts-only=%d | meta-only=%d",
       length(intersect_norm), length(only_in_counts), length(only_in_meta))

# =====================================================================
# 배치 결측 처리
# =====================================================================
missing_batch <- setdiff(required_batch_cols, names(meta_dt))
if (length(missing_batch))
  stop("메타에 배치 필수 컬럼이 없음: ", paste(missing_batch, collapse=","))

meta_inters <- meta_dt[id_norm %in% intersect_norm]

na_mask <- Reduce(`|`, lapply(required_batch_cols,
                              function(v) is_missing_vec(meta_inters[[v]])))
na_ids  <- meta_inters$id_norm[na_mask]

drop_n  <- length(na_ids)
base_n  <- nrow(meta_inters)
drop_fr <- if (base_n == 0) 0 else drop_n / base_n
apply_drop <- (drop_n > 0) && (drop_fr <= tau_drop)

if (apply_drop) {
  logmsg("배치 NA 제외 적용 (%d/%d = %.1f%%)", drop_n, base_n, 100*drop_fr)
  
  meta_dt <- meta_dt[!id_norm %in% na_ids]
  
  norm_map <- data.table(raw = sample_cols_raw, norm = samples_counts_norm)
  remove_raw <- norm_map[norm %in% na_ids]$raw
  keep_raw   <- setdiff(sample_cols_raw, remove_raw)
  
  counts_dt <- cbind(counts_dt[, ..gene_col], counts_dt[, ..keep_raw])
  sample_cols_raw <- keep_raw
  samples_counts_norm <- normalize_id(sample_cols_raw)
  intersect_norm <- intersect(samples_counts_norm, meta_dt$id_norm)
  
} else if (drop_n > 0) {
  warning(sprintf("배치 NA 제외 미적용: %.1f%% > %.1f%% (과도 손실 방지)", 100*drop_fr, 100*tau_drop))
}

# =====================================================================
# 배치 레벨 빈도 기록
# =====================================================================
meta_inters2 <- meta_dt[id_norm %in% intersect_norm]

freq_tbl <- function(v) {
  tb <- as.data.table(table(meta_inters2[[v]], useNA="no"))
  setnames(tb, c("level","n"))
  tb[, rare_flag := n < 3]
  tb[, var := v]
  tb
}

freq_all <- rbindlist(lapply(required_batch_cols, freq_tbl), use.names=TRUE, fill=TRUE)

# =====================================================================
# 리포트 생성
# =====================================================================
all_ids <- unique(c(samples_counts_norm, meta_dt$id_norm))

match_dt <- data.table(
  SECTION="sample_matching",
  id_norm=all_ids,
  in_counts_norm=all_ids %chin% samples_counts_norm,
  in_meta_norm  =all_ids %chin% meta_dt$id_norm,
  in_intersection=all_ids %chin% intersect_norm
)

dup_dt <- rbindlist(list(
  data.table(SECTION="dup_counts_raw",  value=dup_report(dup_counts_raw)),
  data.table(SECTION="dup_meta_raw",    value=dup_report(dup_meta_raw)),
  data.table(SECTION="dup_counts_norm", value=dup_report(dup_counts_norm)),
  data.table(SECTION="dup_meta_norm",   value=dup_report(dup_meta_norm))
))

mismatch_dt <- rbindlist(list(
  data.table(SECTION="counts_only_norm", value=dup_report(only_in_counts)),
  data.table(SECTION="meta_only_norm",   value=dup_report(only_in_meta))
))

drop_dt <- data.table(
  SECTION      ="batch_na_drop_decision",
  drop_n       =drop_n,
  base_n       =base_n,
  drop_frac    =round(100*drop_fr,1),
  max_drop_pct =round(100*tau_drop,1),
  applied      =as.character(apply_drop),
  dropped_ids  =dup_report(na_ids)
)

keep_dt <- rbindlist(list(
  data.table(SECTION="keep_present",
             value=paste(optional_keep_cols[optional_keep_cols %in% names(meta_dt)], collapse=",")),
  data.table(SECTION="keep_missing",
             value=paste(optional_keep_cols[!(optional_keep_cols %in% names(meta_dt))], collapse=","))
))

freq_dt <- copy(freq_all)
freq_dt[, SECTION := "level_counts"]
setcolorder(freq_dt, c("SECTION","var","level","n","rare_flag"))

# =====================================================================
# TSV 저장
# =====================================================================
out_all <- rbindlist(list(match_dt, dup_dt, mismatch_dt, drop_dt, keep_dt, freq_dt),
                     use.names=TRUE, fill=TRUE)

fwrite(out_all, outfile_tsv, sep="\t", quote=FALSE, na="NA")
logmsg("리포트 저장 완료: %s", normalizePath(outfile_tsv, mustWork=TRUE))

# =====================================================================
# 완료
# =====================================================================
logmsg("최종 교집합 샘플 수=%d", length(intersect_norm))
logmsg("counts 샘플 수=%d", length(sample_cols_raw))
logmsg("메타 행 수=%d", nrow(meta_dt))
logmsg("Step 1 완료.")








#!/usr/bin/env Rscript
# =====================================================================
# [Step 2] 메타데이터 정제 (z-score 폐지, 원본 유지)
#  - 배치 요인: phase/hospital/gender → factor (레벨 병합 없음)
#  - 보존 공변량: 원본 값 그대로 유지 (스케일링/표준화 안 함)
#  - airflow_limit: 자동 판별 → 숫자형이면 numeric 그대로, 아니면 factor
#  - 결측 처리: 배치 결측 샘플만 제외
#  - 산출물: out_norm/qc/01_meta_clean.tsv (레벨/결측/제외 사유 기록)
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)    # 빠른 테이블 처리
})

# --------------------- 출력 경로 ---------------------
out_dir <- "out_norm"                                # 루트 출력 폴더
qc_dir  <- file.path(out_dir, "qc")                  # QC 하위 폴더
outfile <- file.path(qc_dir, "01_meta_clean.tsv")    # 리포트 TSV 경로

# --------------------- 변수 세트 ---------------------
batch_vars <- c("phase","hospital","gender")         # 배치 요인(결측 시 샘플 제외)
keep_numeric_vars <- c(                              # 연속형 보존 공변량(원본 유지)
  "basophil_perc","eosinophil_perc","fev1_fvc",
  "lymphocyte_perc","monocyte_perc","neutrophil_perc"
)
keep_factor_vars  <- c("gold_severity")              # 범주형 보존 공변량(원본 유지)
core_keep_vars    <- character(0)                    # 핵심 공변량 없음(결측 제외 기준에 포함 안 함)

# --------------------- 유틸 ---------------------
logmsg <- function(...) {                            # 타임스탬프 로그 함수
  ts <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[%s] %s\n", ts, sprintf(...)))
}

freq_table <- function(dt, var) {
  if (!var %in% names(dt)) {
    return(data.table(var = var, level = NA_character_, n = NA_integer_))
  }
  # NA도 레벨로 집계 (NA만 있어도 1행이 나오도록)
  tb <- as.data.table(table(dt[[var]], useNA = "ifany"))
  setnames(tb, c("level","n"))
  tb[, var := var]
  setcolorder(tb, c("var","level","n"))
  tb[]
}



append_section <- function(dt, section) {            # 리포트 섹션 라벨 부여
  if (!nrow(dt)) dt <- data.table(dummy=NA)[, dummy := NULL]
  dt[, SECTION := section]
  setcolorder(dt, c("SECTION", setdiff(names(dt), "SECTION")))
  dt
}

is_missing <- function(x) is.na(x) | x == ""         # 결측 판정(NA 또는 빈문자)

# --------------------- 전제/폴더 확인 ---------------------
if (!exists("meta_dt")) stop("Step 1의 meta_dt 객체가 필요합니다.")  # Step 1 완료 전제
if (!dir.exists(out_dir)) dir.create(out_dir, TRUE)                  # 출력 폴더 생성
if (!dir.exists(qc_dir))  dir.create(qc_dir,  TRUE)

# --------------------- 작업 복사본 ---------------------
meta_dt_copy <- copy(meta_dt)                         # 원본 보존 위해 복사
logmsg("Step 2 시작")

# --------------------- 1) 배치 요인 factor 변환 ---------------------

# 배치 컬럼 존재/결측률/유니크 레벨 점검
check_batch <- function(dt, cols = c("phase","hospital","gender")) {
  out <- rbindlist(lapply(cols, function(v){
    if (!v %in% names(dt)) return(data.table(var=v, exists=FALSE, n=NA, n_na=NA, na_pct=NA, unique_levels=NA))
    x <- dt[[v]]
    n <- length(x)
    n_na <- sum(is.na(x) | x == "")
    data.table(
      var = v, exists = TRUE, n = n,
      n_na = n_na, na_pct = round(100*n_na/n, 1),
      unique_levels = length(unique(x))
    )
  }), use.names=TRUE, fill=TRUE)
  print(out)
}

check_batch(meta_dt_copy)          # 존재/결측률 요약
print(freq_table(meta_dt_copy, "phase"))    # NA 포함 레벨 분포
print(freq_table(meta_dt_copy, "hospital"))
print(freq_table(meta_dt_copy, "gender"))


lvl_before <- rbindlist(lapply(c("phase","hospital","gender"),
                               function(v) freq_table(meta_dt_copy, v)),
                        use.names=TRUE, fill=TRUE)
lvl_before <- append_section(lvl_before, "levels_original")
str(lvl_before)

for (v in batch_vars) {                               # 배치 변수 존재 시 factor로 변환
  if (v %in% names(meta_dt_copy)) meta_dt_copy[[v]] <- as.factor(meta_dt_copy[[v]])
}

lvl_after <- rbindlist(                               # 변환 후 레벨/표본수 기록
  lapply(batch_vars, function(v) freq_table(meta_dt_copy, v)),
  use.names=TRUE, fill=TRUE
)
lvl_after <- append_section(lvl_after, "levels_after_factor")
str(lvl_after)

# --------------------- 2) 보존 공변량: 원본 유지 ---------------------
# 2-1) 연속형: 아무 처리도 하지 않음(그대로 보존)
#      -> keep_numeric_vars는 존재 여부만 확인하여 리포트에 남김
num_present  <- keep_numeric_vars[keep_numeric_vars %in% names(meta_dt_copy)]
num_missing  <- setdiff(keep_numeric_vars, num_present)

# 2-2) airflow_limit 자동 판별: 숫자형이면 numeric 그대로, 아니면 factor로 변환
afl_levels_dt <- NULL                                  # (범주형일 때) 레벨 기록용
if ("airflow_limit" %in% names(meta_dt_copy)) {        # 컬럼이 있을 때만 처리
  vals_chr <- as.character(meta_dt_copy$airflow_limit) # 문자형으로 확보
  suppressWarnings(vals_num <- as.numeric(vals_chr))   # 숫자 변환 시도(경고 억제)
  # 숫자형으로 깔끔히 변환되고 유니크 값이 충분히 많으면 연속형으로 판단
  is_numeric_like <- all(!is.na(vals_num) | is.na(vals_chr)) &&
    length(unique(na.omit(vals_num))) > 5
  if (is_numeric_like) {
    # 연속형: 그대로 numeric 유지 (스케일링/표준화 없음)
    meta_dt_copy$airflow_limit <- vals_num
    logmsg("[airflow_limit] 자동판단: 연속형 → 원본 numeric 유지")
  } else {
    # 범주형: factor로 변환
    meta_dt_copy$airflow_limit <- as.factor(vals_chr)
    logmsg("[airflow_limit] 자동판단: 범주형 → factor 변환")
    # 레벨/빈도 기록
    afl_levels_dt <- freq_table(meta_dt_copy, "airflow_limit")
    afl_levels_dt <- append_section(afl_levels_dt, "airflow_limit_levels")
  }
} else {
  logmsg("[airflow_limit] 컬럼 없음 — 처리 생략")
}

# 2-3) 기타 범주형 공변량: factor 변환(원본 값 유지의 의미는 타입만 조정)
for (v in keep_factor_vars) {
  if (v %in% names(meta_dt_copy)) meta_dt_copy[[v]] <- as.factor(meta_dt_copy[[v]])
}

# --------------------- 3) 결측 처리(배치만 기준) ---------------------
drop_vars <- batch_vars[batch_vars %in% names(meta_dt_copy)]   # 결측 검사 대상(배치만)
na_mask <- if (length(drop_vars)) {
  Reduce(`|`, lapply(drop_vars, function(v) is_missing(meta_dt_copy[[v]])))
} else {
  rep(FALSE, nrow(meta_dt_copy))
}

dropped <- data.table(                                         # 제외되는 샘플 목록/사유
  id_norm = if ("id_norm" %in% names(meta_dt_copy)) meta_dt_copy$id_norm[na_mask] else NA_character_,
  reason  = if (any(na_mask)) apply(meta_dt_copy[na_mask, ..drop_vars], 1, function(row) {
    miss <- drop_vars[is_missing(row)]
    paste(miss, collapse=";")
  }) else character(0)
)
dropped <- append_section(dropped, "dropped_samples")

meta_dt_clean <- meta_dt_copy[!na_mask]                        # 결측 제외 반영
logmsg("결측 제외: %d → %d (제거 %d개)", nrow(meta_dt_copy), nrow(meta_dt_clean), sum(na_mask))

# --------------------- 4) 리포트/클린 테이블 저장 ---------------------

# (A) 레벨/결측/제외 '로그'는 levels 파일로 저장
report <- rbindlist(
  list(
    lvl_before,
    lvl_after,
    data.table(SECTION="keep_numeric_present", value=paste(num_present, collapse=",")),
    data.table(SECTION="keep_numeric_missing", value=paste(num_missing, collapse=",")),
    dropped,
    afl_levels_dt   # airflow_limit가 범주형일 때만 포함
  ),
  use.names=TRUE, fill=TRUE
)

levels_path <- file.path(qc_dir, "01_meta_levels.tsv")
fwrite(report, levels_path, sep="\t", quote=FALSE, na="NA")
logmsg("레벨/결측/제외 로그 저장: %s", levels_path)

# (B) 샘플×변수 '클린 메타 테이블'을 별도 저장
#     - 반드시 id_norm 포함, 한 행=한 샘플
#     - 배치 요인(factor)와 보존 공변량(원본 값)을 함께 포함
meta_keep_cols <- c(
  "id_norm","phase","hospital","gender",
  "basophil_perc","eosinophil_perc","fev1_fvc",
  "lymphocyte_perc","monocyte_perc","neutrophil_perc",
  "gold_severity","airflow_limit","vol_records_json"
)
meta_out <- as.data.table(meta_dt_clean)[, intersect(meta_keep_cols, names(meta_dt_clean)), with = FALSE]

# id_norm 필수/중복 방지
if (!"id_norm" %in% names(meta_out)) stop("[Step 2] meta_out에 id_norm이 없습니다.")
dup_id <- meta_out[duplicated(id_norm)]$id_norm
if (length(dup_id)) {
  stop(sprintf("[Step 2] id_norm 중복 발견(%d). 예: %s",
               length(dup_id), paste(head(dup_id, 10), collapse=", ")))
}

clean_path <- file.path(qc_dir, "01_meta_clean.tsv")
fwrite(meta_out, clean_path, sep="\t", quote=FALSE, na="NA")
logmsg("클린 메타 저장: %s (rows=%d, cols=%d)", clean_path, nrow(meta_out), ncol(meta_out))

# --------------------- 5) 결과 전달 ---------------------
assign("meta_dt_clean", meta_dt_clean, envir = .GlobalEnv)
logmsg("Step 2 완료")





#!/usr/bin/env Rscript
# =====================================================================
# [Step 3] 저발현 유전자 필터링
#   - counts_dt + meta_dt_clean 을 기반으로 제대로 매칭된 샘플만 사용
#   - 규칙: count ≥ 10을 ≥ max(20% 샘플, 3) 에서 만족하는 유전자만 통과
#   - 총 count=0 유전자 제거
#   - 필터 전/후 유전자 수 요약, PNG 박스플롯 저장
#   - 산출물: out_norm/qc/02_filter_summary.tsv
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# -------------------------
# 0) 사전 체크
# -------------------------
if (!exists("counts_dt"))      stop("[Step 3] counts_dt 객체가 필요합니다.")
if (!exists("meta_dt_clean"))  stop("[Step 3] meta_dt_clean 객체가 필요합니다.")

# 출력 DIR
out_dir <- "out_norm"
qc_dir  <- file.path(out_dir, "qc")
if (!dir.exists(out_dir)) dir.create(out_dir, TRUE)
if (!dir.exists(qc_dir))  dir.create(qc_dir, TRUE)

logmsg <- function(...) {
  ts <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[%s] %s\n", ts, sprintf(...)))
}

# -------------------------
# 1) 샘플 교집합 재정렬(가장 중요!)
# -------------------------

gene_col <- names(counts_dt)[1]                        # 첫 열 = 유전자 ID
sample_cols_raw <- setdiff(names(counts_dt), gene_col) # counts에 실제 있는 샘플 열들

if (length(sample_cols_raw) == 0L)
  stop("[Step 3] counts_dt에 샘플 열이 하나도 없습니다. Step 1을 재확인하세요.")

# 정규화 ID 매핑
norm_map <- data.table(
  raw  = sample_cols_raw,
  norm = normalize_id(sample_cols_raw)
)

# 메타에서 살아남은 샘플 목록
meta_ids <- meta_dt_clean$id_norm

# 정규화된 ID 기반 교집합
keep_norm <- intersect(norm_map$norm, meta_ids)

# 진단 메시지
only_in_counts <- setdiff(norm_map$norm, meta_ids)
only_in_meta   <- setdiff(meta_ids, norm_map$norm)
logmsg("샘플 교집합: %d / counts-only=%d / meta-only=%d",
       length(keep_norm), length(only_in_counts), length(only_in_meta))

if (length(keep_norm) == 0L) {
  stop("[Step 3] 샘플 교집합이 0개입니다. Step 1/2의 ID 정규화, 결측 제외 로직을 점검하세요.")
}

# 프린트용 예시
logmsg("counts_only 예시: %s", paste(head(only_in_counts, 5), collapse=","))
logmsg("meta_only 예시: %s", paste(head(only_in_meta, 5), collapse=","))

# raw 열명 매핑
keep_raw <- norm_map[norm %chin% keep_norm]$raw

# 메타 순서에 맞게 정렬
order_norm <- intersect(meta_ids, keep_norm)  # meta 순서 기준
keep_raw   <- norm_map[match(order_norm, norm)]$raw

# counts_dt를 gene_col + 교집합 열만 유지
counts_dt <- cbind(
  counts_dt[, ..gene_col],
  counts_dt[, ..keep_raw]
)
sample_cols <- keep_raw

# 행렬 변환
counts_mat <- as.matrix(counts_dt[, ..sample_cols])
storage.mode(counts_mat) <- "double"

# 샘플 수 재계산
n_samples <- ncol(counts_mat)
logmsg("정렬된 샘플 수: %d", n_samples)

if (n_samples == 0L)
  stop("[Step 3] 내부 오류: 재정렬 후에도 샘플 수 0")

# -------------------------
# 2) 필터 임계 계산
# -------------------------

min_count_threshold <- 10     # count ≥ 10
min_prop_samples    <- 0.20   # 전체 샘플의 20%
min_abs_samples     <- 3      # 또는 최소 3개 샘플

# 20% 샘플 수 vs 3 → 더 큰 값 선택 → 단, 총 샘플수 초과하면 cap
min_required_samples <- max(
  ceiling(min_prop_samples * n_samples),   # 20% 기준
  min_abs_samples                          # 3 기준
)
min_required_samples <- min(min_required_samples, n_samples)

logmsg("필터 기준: count ≥ %d in ≥ %d samples (총 %d개 샘플)",
       min_count_threshold, min_required_samples, n_samples)

# -------------------------
# 3) 필터링 수행
# -------------------------

# 유전자별 count≥10인 샘플 수
keep_idx <- rowSums(counts_mat >= min_count_threshold) >= min_required_samples

# 총 카운트=0 유전자 제거
nonzero_idx <- rowSums(counts_mat) > 0

final_idx <- keep_idx & nonzero_idx

n_before <- nrow(counts_mat)
n_after  <- sum(final_idx)

logmsg("유전자 필터링: %d → %d (%.1f%% 남김)",
       n_before, n_after, 100 * n_after / n_before)

# 필터 적용
counts_mat_filt <- counts_mat[final_idx, , drop=FALSE]
counts_dt_filt  <- data.table(
  Geneid = counts_dt[[gene_col]][final_idx],
  counts_mat_filt
)

# -------------------------
# 4) QC 요약 저장
# -------------------------

summary_dt <- data.table(
  metric = c("n_samples", "n_genes_before", "n_genes_after"),
  value  = c(n_samples, n_before, n_after)
)

fwrite(summary_dt, file.path(qc_dir, "02_filter_summary.tsv"),
       sep="\t", quote=FALSE)

logmsg("QC 요약 저장 완료: 02_filter_summary.tsv")

# -------------------------
# 5) 박스플롯 (Before / After) PNG 저장
# -------------------------

# long format 변환
long_before <- melt(
  data.table(counts_mat),
  measure.vars = colnames(counts_mat),
  variable.name = "sample",
  value.name = "count"
)

long_after <- melt(
  data.table(counts_mat_filt),
  measure.vars = colnames(counts_mat_filt),
  variable.name = "sample",
  value.name = "count"
)

# Before plot
p1 <- ggplot(long_before, aes(x = sample, y = log1p(count))) +
  geom_boxplot(outlier.shape = NA) +
  theme_bw() +
  labs(title = "Gene-wise count distribution (Before filter)",
       x = "Sample", y = "log1p(count)") +
  theme(axis.text.x = element_text(angle=90, hjust=1, vjust=0.5),
        plot.title = element_text(hjust=0.5))

ggsave(
  filename = file.path(qc_dir, "boxplot_counts_before.png"),
  plot = p1, width = max(8, n_samples * 0.12), height = 5,
  dpi = 300, units = "in", limitsize = FALSE
)

# After plot
p2 <- ggplot(long_after, aes(x = sample, y = log1p(count))) +
  geom_boxplot(outlier.shape = NA) +
  theme_bw() +
  labs(title = "Gene-wise count distribution (After filter)",
       x = "Sample", y = "log1p(count)") +
  theme(axis.text.x = element_text(angle=90, hjust=1, vjust=0.5),
        plot.title = element_text(hjust=0.5))

ggsave(
  filename = file.path(qc_dir, "boxplot_counts_after.png"),
  plot = p2, width = max(8, n_samples * 0.12), height = 5,
  dpi = 300, units = "in", limitsize = FALSE
)

logmsg("박스플롯 PNG 저장 완료.")

# -------------------------
# 6) 결과 export
# -------------------------

assign("counts_dt_filt", counts_dt_filt, envir = .GlobalEnv)
assign("counts_mat_filt", counts_mat_filt, envir = .GlobalEnv)

logmsg("Step 3 완료 — counts_dt_filt / counts_mat_filt 생성")









#!/usr/bin/env Rscript
# =====================================================================
# [Step 4] DESeq2 사이즈팩터·분산추정 & VST 변환
#   - DESeqDataSet: ~1 (보존 공변량 없이)  ※ VST용
#   - estimateSizeFactors()로 라이브러리 크기 보정
#   - varianceStabilizingTransformation(blind=TRUE)로 VST 행렬 생성
#   - 산출: expr_vst (log2 유사 스케일, 등분산 성질)
#   - 저장: out_norm/expr0.tsv (평면), out_norm/objects_normalized.rds (리스트)
# =====================================================================
logmsg("[Step 4] DESeq2 VST 변환 시작")

suppressPackageStartupMessages({
  library(DESeq2)
})

# ----------------------------------------------------------
# 0) 전제: meta_dt_clean, counts_dt_filt 가 step3까지 준비된 상태
# ----------------------------------------------------------


# ==========================================================
# 1) counts 열 이름 정규화 : raw → norm
# ==========================================================
gene_col <- names(counts_dt_filt)[1]                         # gene ID 열
sample_cols_raw <- setdiff(names(counts_dt_filt), gene_col)  # raw sample 열

# 정규화 매핑 테이블 생성
map_dt <- data.table(
  raw  = sample_cols_raw,              # 원본 이름
  norm = normalize_id(sample_cols_raw) # 정규화된 이름
)

# 정규화 후 중복 체크 (치명적이므로 중단)
dup_norm <- map_dt[duplicated(norm) | duplicated(norm, fromLast = TRUE)]
if (nrow(dup_norm) > 0L) {
  stop(
    "[Step 4] 정규화 후 중복 sample명 발생. 예시:\n",
    paste(head(paste(dup_norm$raw, "→", dup_norm$norm), 20), collapse="\n")
  )
}

# 실제 counts_dt_filt의 컬럼명을 정규화된 이름으로 교체
setnames(counts_dt_filt,
         old = c(gene_col, map_dt$raw),
         new = c(gene_col, map_dt$norm))

sample_cols_norm <- setdiff(names(counts_dt_filt), gene_col)


# ==========================================================
# 2) meta와 counts 교집합 확정 & 순서 정렬
# ==========================================================
meta_ids <- meta_dt_clean$id_norm
keep_ids <- intersect(sample_cols_norm, meta_ids)

if (length(keep_ids) == 0) {
  stop("[Step 4] counts와 meta의 ID 교집합 0개. 정규화 규칙 점검 필요.")
}

# meta 순서대로 IDs 정렬
order_ids <- intersect(meta_ids, keep_ids)

# counts 재정렬: geneid + order_ids
counts_dt_filt <- cbind(
  counts_dt_filt[, ..gene_col],
  counts_dt_filt[, ..order_ids]
)

# meta도 같은 순서로 정렬
meta_used <- meta_dt_clean[id_norm %chin% order_ids]
meta_used <- meta_used[match(order_ids, meta_used$id_norm)]

# strict identical check
lhs <- meta_used$id_norm
rhs <- setdiff(names(counts_dt_filt), gene_col)

if (!identical(lhs, rhs)) {
  bad <- which(lhs != rhs)
  stop(sprintf(
    "[Step 4] meta와 counts 열 순서 불일치. 첫번째 mismatch: meta=%s, counts=%s",
    lhs[bad[1]], rhs[bad[1]]
  ))
}

logmsg("[Step 4] meta / counts 정렬 완료: %d samples", length(order_ids))


# ==========================================================
# 3) counts matrix 구성 (정수형 강제)
# ==========================================================
gene_ids <- counts_dt_filt[[gene_col]]

counts_mat <- as.matrix(counts_dt_filt[, ..order_ids])
storage.mode(counts_mat) <- "double"

if (any(is.na(counts_mat)))
  stop("[Step 4] counts_mat 에 NA 존재")
if (any(counts_mat < 0))
  stop("[Step 4] counts_mat 에 음수 존재")

counts_mat <- round(counts_mat)           # 반올림
storage.mode(counts_mat) <- "integer"     # DESeq2가 integer 요구
rownames(counts_mat) <- gene_ids
colnames(counts_mat) <- order_ids


# ==========================================================
# 4) colData 생성
# ==========================================================
coldata <- as.data.frame(meta_used)
rownames(coldata) <- coldata$id_norm

logmsg("[Step 4] colData 생성 완료 (%d rows)", nrow(coldata))


# ==========================================================
# 5) DESeqDataSet 구성 (~1)
# ==========================================================
dds <- DESeqDataSetFromMatrix(
  countData = counts_mat,
  colData   = coldata,
  design    = ~ 1              # VST용: 디자인 불필요
)

# size factor 추정
dds <- estimateSizeFactors(dds)

# dispersion 추정
dds <- estimateDispersions(dds)

# VST 변환 (blind=TRUE 권고)
vst_mat <- assay(varianceStabilizingTransformation(dds, blind = TRUE))


# ==========================================================
# 6) 저장
# ==========================================================
# 평면 출력(expr0.tsv)
fwrite(
  data.table(Geneid = rownames(vst_mat), vst_mat),
  file = file.path(out_dir, "expr0.tsv"),
  sep="\t"
)

logmsg("[Step 4] VST 행렬 저장 완료: expr0.tsv (genes=%d, samples=%d)",
       nrow(vst_mat), ncol(vst_mat))

# objects_normalized.rds 저장 (★ 추가)
step4_list <- list(
  expr_vst = vst_mat,
  samples  = colnames(vst_mat),
  meta     = coldata
)
saveRDS(step4_list, file = file.path(out_dir, "objects_normalized.rds"))
logmsg("[Step 4] objects_normalized.rds 저장 완료")

logmsg("[Step 4] 완료")



#!/usr/bin/env Rscript
# =====================================================================
# [Step 5] 배치 진단 (보정 전, VST 기준)
#   - 입력 우선순위: TSV(expr0.tsv, 01_meta_clean.tsv) → 메모리 객체(expr_vst, meta_dt_clean)
#   - PCA: PC1–PC2 (색: phase/hospital/gender, 모양: 연속형 공변량 이분화)
#   - Scree: 분산 설명률/누적(≥50% 도달 K)
#   - PC–변수 상관: 범주(ANOVA/η²), 연속(피어슨/스피어만)
#   - RLE(Boxplot): 샘플 간 위치/산포 진단
#   - 산출물:
#       out_norm/qc/pca_before.png            (phase 기본판)
#       out_norm/qc/pca_before_phase.png
#       out_norm/qc/pca_before_hospital.png
#       out_norm/qc/pca_before_gender.png
#       out_norm/qc/pca_scree_before.png
#       out_norm/qc/pca_cor_before.tsv
#       out_norm/qc/boxplot_vst.png
# =====================================================================

suppressPackageStartupMessages({                  # 패키지 로드 메시지 억제
  library(data.table)                             # 빠른 I/O 및 데이터 처리
  library(ggplot2)                                # 시각화
  library(matrixStats)                            # 행/열 단위 통계(행 중앙값 등)
  library(scales)                                 # 퍼센트 포맷 등
})

logmsg <- function(...)                           # 타임스탬프 포함 로그 함수
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sprintf(...)))

# -------------------------------
# 0) 경로/입력 로딩 (TSV 우선)
# -------------------------------
out_dir <- "out_norm"                              # 루트 출력 폴더
qc_dir  <- file.path(out_dir, "qc")                # QC 출력 폴더
if (!dir.exists(out_dir)) dir.create(out_dir, TRUE)# 폴더 없으면 생성
if (!dir.exists(qc_dir))  dir.create(qc_dir, TRUE) # 폴더 없으면 생성

expr_tsv_path   <- file.path(out_dir, "expr0.tsv")           # Step4 산출 VST 평면 파일
meta_clean_path <- file.path(qc_dir,  "01_meta_clean.tsv")   # Step2 산출 메타 정제본

if (file.exists(expr_tsv_path) && file.exists(meta_clean_path)) {     # TSV 두 파일이 모두 있으면
  logmsg("[Step 5] TSV 입력 사용: expr0.tsv + 01_meta_clean.tsv")     # 로그 출력
  expr_dt <- fread(expr_tsv_path)                                      # expr0.tsv 로드
  gene_col <- names(expr_dt)[1]                                        # 첫 열명(유전자 ID)
  gene_ids <- expr_dt[[gene_col]]                                      # 유전자 ID 벡터
  expr_mat <- as.matrix(expr_dt[, -1, with = FALSE])                   # 수치 행렬로 변환
  storage.mode(expr_mat) <- "double"                                   # 숫자형 강제
  rownames(expr_mat) <- gene_ids                                       # 행이름=유전자 ID
  expr_vst <- expr_mat                                                 # expr_vst로 채택
  meta_dt_clean <- fread(meta_clean_path)                              # 메타 정제본 로드
  # expr0.tsv, 01_meta_clean.tsv 로드 직후
  if ("SECTION" %in% names(meta_dt_clean)) {
    stop(paste0(
      "[Step 5] 01_meta_clean.tsv가 메타 테이블이 아니라 '레벨 로그'입니다.\n",
      " - 로그는 out_norm/qc/01_meta_levels.tsv 로 보관하고,\n",
      " - 샘플×변수 형식의 메타 테이블을 out_norm/qc/01_meta_clean.tsv 로 저장하세요."
    ))
  }
  if (!"id_norm" %in% names(meta_dt_clean))                            # id_norm 존재 확인
    stop("[Step 5] 01_meta_clean.tsv에 id_norm 컬럼이 필요합니다.")
} else {                                                                # TSV 세트가 없으면
  logmsg("[Step 5] TSV 세트 없음 → 메모리 객체 시도(expr_vst, meta_dt_clean)") # 로그
  if (!exists("expr_vst") || !exists("meta_dt_clean"))                 # 메모리에도 없으면
    stop("[Step 5] expr0.tsv/01_meta_clean.tsv 또는 expr_vst/meta_dt_clean 중 하나가 필요합니다.")
}

# 샘플 ID 정렬/검증
sample_ids <- colnames(expr_vst)                                       # VST 열의 샘플 ID
if (!all(sample_ids %in% meta_dt_clean$id_norm))                       # 메타에 모든 샘플 존재해야 함
  stop("[Step 5] expr_vst의 샘플이 meta_dt_clean$id_norm에 모두 존재해야 합니다.")
meta_used <- meta_dt_clean[match(sample_ids, meta_dt_clean$id_norm)]   # expr 순서로 메타 정렬
if (!identical(meta_used$id_norm, sample_ids))                         # 순서 검증
  stop("[Step 5] 메타/표현행렬 샘플 순서 불일치.")

# -------------------------------
# 1) PCA 계산 (행=gene, 열=sample → prcomp는 행=관측치)
# -------------------------------
X <- t(expr_vst)                                                       # 샘플×유전자 형태로 전치
pc <- prcomp(X, center = TRUE, scale. = FALSE)                         # 평균중심만 수행(VST는 분산 안정화됨)
var_expl <- pc$sdev^2                                                  # PC별 분산
var_expl_ratio <- var_expl / sum(var_expl)                             # 분산 설명률
cum_ratio <- cumsum(var_expl_ratio)                                    # 누적 설명률
K50 <- which(cum_ratio >= 0.50)[1]                                     # 누적 50% 도달 최소 PC 번호
if (is.na(K50)) K50 <- ncol(pc$x)                                      # 방어: 전부 사용

logmsg("PCA 완료: PCs=%d, 누적50%% K=%d, PC1=%.1f%%, PC2=%.1f%%",
       ncol(pc$x), K50, 100*var_expl_ratio[1], 100*var_expl_ratio[2])  # 로그

# PCA 점수 + 메타 병합
pca_dt <- as.data.table(pc$x[, 1:max(2, K50), drop = FALSE])           # PC1..max(2,K50) 점수
pca_dt[, id_norm := rownames(pc$x)]                                    # 샘플 ID 열 추가
pca_dt <- merge(pca_dt, meta_used[, .(id_norm, phase, hospital, gender)], by = "id_norm") # 메타 선택 병합

# -------------------------------
# 2) 모양(shape)용 연속형 공변량 이분화 (있을 때만)
# -------------------------------
cont_candidates <- c("fev1_fvc","basophil_perc","eosinophil_perc",
                     "lymphocyte_perc","monocyte_perc","neutrophil_perc") # 연속형 후보 목록
cont_avail <- cont_candidates[cont_candidates %in% names(meta_used)]      # 실제 존재 변수만
shape_var <- if (length(cont_avail) > 0) cont_avail[1] else NA            # 첫 변수 선택(없으면 NA)

if (!is.na(shape_var)) {                                                  # 연속형이 있으면
  v <- meta_used[[shape_var]]                                             # 값 추출
  med <- median(v, na.rm = TRUE)                                          # 중앙값 계산
  pca_dt[, shape_bin := factor(ifelse(v <= med,                            # 중앙값 기준 low/high 라벨
                                      paste0(shape_var,"_low"),
                                      paste0(shape_var,"_high")))]
} else {
  pca_dt[, shape_bin := factor("all")]                                    # 없으면 단일 레벨
}

# -------------------------------
# 3) PCA 플롯 저장 (phase/hospital/gender) + 기본판 pca_before.png
# -------------------------------
plot_pca <- function(color_col, out_png) {                                # 색 변수와 경로를 받아
  stopifnot(color_col %in% c("phase","hospital","gender"))                # 유효성 검사
  gg <- ggplot(pca_dt, aes(x = PC1, y = PC2,                               # PC1-PC2 산점도
                           color = .data[[color_col]], shape = shape_bin)) +
    geom_point(alpha = 0.85, size = 2)                                    # 포인트 스타일
  gg <- gg +
    labs(title = sprintf("PCA before correction — color=%s, shape=%s",    # 제목
                         color_col, ifelse(is.na(shape_var), "none", shape_var)),
         x = sprintf("PC1 (%.1f%%)", 100*var_expl_ratio[1]),              # PC1 라벨(설명률)
         y = sprintf("PC2 (%.1f%%)", 100*var_expl_ratio[2])) +            # PC2 라벨(설명률)
    theme_bw(base_size = 12) +                                            # 테마
    theme(legend.position = "right")                                      # 범례 위치
  ggsave(out_png, gg, width = 7, height = 5, dpi = 200)                   # PNG 저장
  logmsg("PCA 저장: %s", out_png)                                         # 로그
}

plot_pca("phase",    file.path(qc_dir, "pca_before_phase.png"))           # phase 색 플롯 저장
plot_pca("hospital", file.path(qc_dir, "pca_before_hospital.png"))        # hospital 색 플롯 저장
plot_pca("gender",   file.path(qc_dir, "pca_before_gender.png"))          # gender 색 플롯 저장

file.copy(file.path(qc_dir, "pca_before_phase.png"),                      # 명세 기본 파일명(pca_before.png)은
          to = file.path(qc_dir, "pca_before.png"), overwrite = TRUE)     # phase 버전을 기본으로 복사

# Scree plot (분산/누적)
scree_dt <- data.table(PC = seq_along(var_expl_ratio),                    # PC 인덱스
                       var = var_expl_ratio,                              # 분산 설명률
                       cum = cum_ratio)                                   # 누적 설명률
gg_scree <- ggplot(scree_dt, aes(PC, var)) +                              # 막대: 분산 설명률
  geom_col() +                                                            # 막대 그리기
  geom_line(aes(y = cum), linewidth = 0.7) +                              # 누적선
  geom_point(aes(y = cum), size = 1.5) +                                  # 누적 포인트
  geom_hline(yintercept = 0.5, linetype = 2) +                            # 50% 가이드선
  scale_y_continuous(labels = percent_format(accuracy = 1)) +             # y축 퍼센트
  labs(title = "Scree (Before Batch Correction)",                         # 제목
       x = "PC", y = "Explained / Cumulative") +                          # 라벨
  theme_bw(base_size = 12)                                                # 테마
ggsave(file.path(qc_dir, "pca_scree_before.png"), gg_scree, width = 7, height = 5, dpi = 200) # 저장
logmsg("Scree 저장: %s", file.path(qc_dir, "pca_scree_before.png"))       # 로그

# -------------------------------
# 4) PC–변수 상관 요약 (PC1..K50)
# -------------------------------
# 연속형 상관(피어슨/스피어만)
corr_cont <- function(y, x) {                                             # y=PC 벡터, x=연속형
  ok <- is.finite(y) & is.finite(x)                                       # 유효값 인덱스
  if (sum(ok) < 3) return(list(pearson=NA, p_pearson=NA,                  # 표본 부족 시 NA
                               spearman=NA, p_spearman=NA))
  cp <- suppressWarnings(cor.test(y[ok], x[ok], method = "pearson"))      # 피어슨 상관
  cs <- suppressWarnings(cor.test(y[ok], x[ok], method = "spearman"))     # 스피어만 상관
  list(pearson=unname(cp$estimate), p_pearson=cp$p.value,                 # 결과 리스트 구성
       spearman=unname(cs$estimate), p_spearman=cs$p.value)
}

# 범주형 상관(ANOVA/η²)
corr_cat <- function(y, f) {                                              # y=PC 벡터, f=범주형
  ok <- is.finite(y) & !is.na(f)                                          # 유효 인덱스
  f <- droplevels(as.factor(f[ok]))                                       # 사용 레벨만
  y <- y[ok]                                                              # y 필터
  if (length(unique(f)) < 2)                                              # 레벨<2면 불가
    return(list(eta2=NA, p_anova=NA, k=length(unique(f))))
  fit <- try(lm(y ~ f), silent = TRUE)                                    # 선형모형 적합
  if (inherits(fit, "try-error"))                                         # 실패 시 NA 반환
    return(list(eta2=NA, p_anova=NA, k=length(unique(f))))
  a <- anova(fit)                                                         # ANOVA 테이블
  ssb <- a["f", "Sum Sq"]                                                 # 집단간 제곱합
  sst <- sum(a[,"Sum Sq"])                                                # 총 제곱합
  eta2 <- ifelse(sst > 0, ssb/sst, NA_real_)                              # η² 계산
  p    <- a["f", "Pr(>F)"]                                                # p값
  list(eta2=eta2, p_anova=p, k=length(unique(f)))                         # 결과 반환
}

batch_factors <- c("phase","hospital","gender")                           # 배치(범주형)
keep_numeric  <- c("basophil_perc","eosinophil_perc","fev1_fvc",          # 연속형 후보
                   "lymphocyte_perc","monocyte_perc","neutrophil_perc")

pc_names <- paste0("PC", seq_len(K50))                                    # 분석할 PC 이름
res_list <- list()                                                        # 결과 누적용

for (pcn in pc_names) {                                                   # 각 PC 반복
  y <- pca_dt[[pcn]]                                                      # PC 점수
  for (vf in batch_factors) {                                             # 범주형 상관
    if (vf %in% names(pca_dt)) {                                          # 존재 시
      out <- corr_cat(y, pca_dt[[vf]])                                    # ANOVA/η²
      res_list[[length(res_list)+1]] <- data.table(                       # 결과 추가
        pc = pcn, var = vf, type = "categorical",
        stat = "eta2", value = out$eta2, p = out$p_anova, k = out$k
      )
    }
  }
  for (vn in keep_numeric) {                                              # 연속형 상관
    if (vn %in% names(meta_used)) {                                       # 존재 시
      out <- corr_cont(y, as.numeric(meta_used[[vn]]))                    # 피어슨/스피어만
      res_list[[length(res_list)+1]] <- data.table(                       # 피어슨 기록
        pc = pcn, var = vn, type = "continuous",
        stat = "pearson", value = out$pearson, p = out$p_pearson
      )
      res_list[[length(res_list)+1]] <- data.table(                       # 스피어만 기록
        pc = pcn, var = vn, type = "continuous",
        stat = "spearman", value = out$spearman, p = out$p_spearman
      )
    }
  }
}

cor_dt <- rbindlist(res_list, use.names = TRUE, fill = TRUE)              # 상관 결과 결합
fwrite(cor_dt, file.path(qc_dir, "pca_cor_before.tsv"), sep = "\t")       # TSV 저장
logmsg("상관 요약 저장: %s", file.path(qc_dir, "pca_cor_before.tsv"))     # 로그

# -------------------------------
# 5) RLE(Boxplot) — 샘플 간 위치/산포
# -------------------------------
gene_meds <- rowMedians(expr_vst, na.rm = TRUE)                           # 유전자별 중앙값
rle_mat <- sweep(expr_vst, 1, gene_meds, FUN = "-")                       # (값 - 유전자 중앙값)
rle_dt <- as.data.table(t(rle_mat))                                       # 샘플×유전자 형태로 전치
rle_dt[, id_norm := colnames(expr_vst)]                                   # 샘플 ID 열 추가
rle_long <- melt(rle_dt, id.vars = "id_norm",                             # long 포맷 변환
                 variable.name = "gene", value.name = "rle")

ord <- order(meta_used$hospital, meta_used$phase, meta_used$gender)       # 병원/페이즈/성별 순 정렬
rle_long$id_norm <- factor(rle_long$id_norm, levels = meta_used$id_norm[ord]) # x축 순서 지정

gg_rle <- ggplot(rle_long, aes(x = id_norm, y = rle)) +                   # RLE 박스플롯
  geom_boxplot(outlier.size = 0.2) +                                      # 박스플롯 스타일
  labs(title = "RLE (VST, Before Batch Correction)",                      # 제목
       x = "Samples (ordered by hospital/phase/gender)",                  # x 라벨
       y = "RLE (expr - gene median)") +                                  # y 라벨
  theme_bw(base_size = 11) +                                              # 테마
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())    # x축 라벨 숨김
ggsave(file.path(qc_dir, "boxplot_vst.png"), gg_rle, width = 9, height = 5, dpi = 200) # 저장
logmsg("RLE 박스플롯 저장: %s", file.path(qc_dir, "boxplot_vst.png"))      # 로그

logmsg("[Step 5] 완료 — PCA/상관/RLE 산출")                                # 종료 로그









#!/usr/bin/env Rscript
# =====================================================================
# [Step 6] limma::removeBatchEffect — batch(phase, hospital)만 제거
#   + 보정 전/후 PCA, RLE, 분포(boxplot) 비교 PNG 저장
#   - 공변량 미사용(순수 batch-only)
#   - 입력: expr_vst, meta_dt_clean  (메모리 또는 RDS에서 자동 로드)
#   - 출력:
#       * out_norm/expr_adj.tsv
#       * out_norm/objects_normalized.rds (expr_adj 추가/갱신)
#       * out_norm/qc/06_batch_adjust_log.tsv
#       * out_norm/qc/pca_before_phase.png, pca_before_hospital.png
#       * out_norm/qc/pca_after_phase.png,  pca_after_hospital.png
#       * out_norm/qc/rle_before.png, rle_after.png
#       * out_norm/qc/boxplot_vst.png, boxplot_adj.png
#=====================================================================

# =====================[ Step 6 — 안전 모드 배치 보정 ]=====================
suppressPackageStartupMessages({ library(data.table); library(limma) })

logmsg <- function(...) cat(sprintf("[%s] %s\n",
                                    format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sprintf(...)))

out_dir <- "out_norm"; qc_dir <- file.path(out_dir, "qc")
dir.create(qc_dir, TRUE, TRUE)

# 0) 입력 확보: 메모리 없으면 RDS에서 로드
rds_path <- file.path(out_dir, "objects_normalized.rds")
if (!exists("expr_vst") || !exists("meta_dt_clean")) {
  if (!file.exists(rds_path)) stop("[Step6] objects_normalized.rds 없음.")
  obj <- readRDS(rds_path)
  if (!exists("expr_vst"))      expr_vst      <- obj$expr_vst
  if (!exists("meta_dt_clean")) meta_dt_clean <- as.data.table(obj$meta %||% obj$meta_used %||% obj$meta_dt_clean)
}

stopifnot(is.matrix(expr_vst))
stopifnot("id_norm" %in% names(meta_dt_clean))
stopifnot(all(c("phase","hospital") %in% names(meta_dt_clean)))

# 1) 샘플 정렬
vst_ids   <- colnames(expr_vst)
meta_ids  <- meta_dt_clean$id_norm
keep      <- intersect(vst_ids, meta_ids)
if (!length(keep)) stop("[Step6] 샘플 교집합 0개.")

ord_ids   <- intersect(meta_ids, keep) # 메타 순서
expr_vst  <- expr_vst[, ord_ids, drop=FALSE]
meta_use  <- meta_dt_clean[id_norm %chin% ord_ids][match(ord_ids, id_norm)]
stopifnot(identical(colnames(expr_vst), meta_use$id_norm))

# 2) 팩터 준비 + 진단
meta_use[, phase    := factor(phase)]
meta_use[, hospital := factor(hospital)]

tab <- meta_use[, .N, by=.(phase, hospital)][order(-N)]
fwrite(tab, file.path(qc_dir, "step6_phase_hospital_counts.tsv"), sep="\t")

lev_phase    <- nlevels(meta_use$phase)
lev_hospital <- nlevels(meta_use$hospital)
logmsg("[Step6] levels: phase=%d, hospital=%d", lev_phase, lev_hospital)

# 3) 두 요인 동시 보정 시도
expr_adj <- NULL
try_two_factor <- function() {
  if (lev_phase > 1L && lev_hospital > 1L &&
      all(!is.na(meta_use$phase)) && all(!is.na(meta_use$hospital))) {
    logmsg("[Step6] try: removeBatchEffect(batch=phase, batch2=hospital)")
    limma::removeBatchEffect(x = expr_vst,
                             batch  = meta_use$phase,
                             batch2 = meta_use$hospital,
                             design = NULL)
  } else {
    stop("[Step6] 두 요인 보정 불가: 단일 레벨 또는 NA 존재")
  }
}

ok <- FALSE
res <- try( try_two_factor(), silent = TRUE )
if (!inherits(res, "try-error")) {
  expr_adj <- res; ok <- TRUE
  logmsg("[Step6] OK: two-factor batch removal")
} else {
  logmsg("[Step6] two-factor 실패: %s", as.character(res))
}

# 4) 폴백1: 상호작용 배치(phase×hospital)를 단일 배치로 보정
if (!ok) {
  meta_use[, phase_hosp := interaction(phase, hospital, drop = TRUE)]
  lev_ph <- nlevels(meta_use$phase_hosp)
  logmsg("[Step6] try: removeBatchEffect(batch=phase:hospital), levels=%d", lev_ph)
  res2 <- try(
    limma::removeBatchEffect(x = expr_vst,
                             batch  = meta_use$phase_hosp,
                             design = NULL),
    silent = TRUE
  )
  if (!inherits(res2, "try-error")) {
    expr_adj <- res2; ok <- TRUE
    logmsg("[Step6] OK: interaction-batch removal")
  } else {
    logmsg("[Step6] interaction 실패: %s", as.character(res2))
  }
}

# 5) 폴백2: 배치별 평균-중앙화(mean-centering)
if (!ok) {
  logmsg("[Step6] 최종 폴백: 배치별 mean-centering")
  
  # 상호작용 배치 컬럼이 없으면 생성
  if (!("phase_hosp" %in% names(meta_use))) {
    meta_use[, phase_hosp := interaction(phase, hospital, drop = TRUE)]
  }
  # NA 방어 + 레벨 정리
  grp <- droplevels(factor(meta_use$phase_hosp))
  if (any(is.na(grp))) {
    # NA가 있으면 해당 샘플을 임시 그룹으로 분리
    levels(grp) <- c(levels(grp), "NA_GROUP")
    grp[is.na(grp)] <- "NA_GROUP"
    grp <- droplevels(grp)
  }
  
  # 그룹이 1개뿐이면 중앙화 의미가 없으므로 원본 반환
  if (nlevels(grp) < 2L) {
    logmsg("[Step6] 그룹 레벨이 1개뿐 → mean-centering 생략, expr_adj <- expr_vst")
    expr_adj <- expr_vst
  } else {
    # (S × G)에서 그룹평균 계산 → 샘플별 그룹평균 매칭 → (G × S)로 복원
    Xt <- t(expr_vst)                                 # (samples × genes)
    grp_chr <- as.character(grp)
    grp_mu_t <- rowsum(Xt, group = grp_chr) / as.vector(table(grp_chr))  # (groups × genes)
    grp_mu_per_sample_t <- grp_mu_t[grp_chr, , drop = FALSE]             # (samples × genes)
    global_mu <- rowMeans(expr_vst)                                      # (genes)
    expr_adj <- t( Xt - grp_mu_per_sample_t ) + global_mu                # (genes × samples)
    rm(Xt, grp_mu_t, grp_mu_per_sample_t)
  }
  
  stopifnot(is.matrix(expr_adj), all(dim(expr_adj) == dim(expr_vst)))
  logmsg("[Step6] OK: mean-centering fallback (groups=%d)", nlevels(grp))
}

# 6) 저장
data.table::fwrite(
  data.table(Geneid = rownames(expr_adj), expr_adj),
  file.path(out_dir, "expr_adj.tsv"), sep="\t", quote=FALSE
)
# RDS 병합 저장
if (file.exists(rds_path)) {
  obj <- readRDS(rds_path); obj$expr_adj <- expr_adj; saveRDS(obj, rds_path)
} else {
  saveRDS(list(expr_adj = expr_adj), rds_path)
}
logmsg("[Step6] 완료: expr_adj dim = %d x %d", nrow(expr_adj), ncol(expr_adj))

# ======================================================================



#!/usr/bin/env Rscript
# =====================================================================
# [Step 7] removeBatchEffect 전/후 QC 플롯 저장 (PCA, RLE)
#   - 입력: expr_vst, expr_adj, meta_dt_clean (메모리 또는 RDS에서 로드)
#   - 출력:
#       * out_norm/qc/06_pca_before_after.png
#       * out_norm/qc/06_rle_before_after.png
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(matrixStats)
})

logmsg <- function(...) cat(sprintf("[%s] %s\n",
                                    format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sprintf(...)))

out_dir <- "out_norm"
qc_dir  <- file.path(out_dir, "qc")
pca_dir <- file.path(qc_dir, "pca_all")
dir.create(pca_dir, showWarnings = FALSE, recursive = TRUE)

# ---------- 입력 로드 ----------
expr_tsv  <- file.path(out_dir, "expr0.tsv")
meta_tsv  <- file.path(qc_dir,  "01_meta_clean.tsv")
adj_tsv   <- file.path(out_dir, "expr_adj.tsv")       # 선택

if (!file.exists(expr_tsv)) stop("없음: out_norm/expr0.tsv")
if (!file.exists(meta_tsv)) stop("없음: out_norm/qc/01_meta_clean.tsv")

expr_dt <- fread(expr_tsv)
gene_col <- names(expr_dt)[1]
expr_mat <- as.matrix(expr_dt[, -1, with = FALSE])
rownames(expr_mat) <- expr_dt[[gene_col]]
storage.mode(expr_mat) <- "double"
expr_vst <- expr_mat

meta_dt_clean <- fread(meta_tsv)
if (!"id_norm" %in% names(meta_dt_clean)) {
  stop("01_meta_clean.tsv에 id_norm 컬럼이 필요합니다.")
}

has_after <- file.exists(adj_tsv)
if (has_after) {
  adj_dt <- fread(adj_tsv)
  stopifnot(names(adj_dt)[1] == gene_col)
  adj_mat <- as.matrix(adj_dt[, -1, with = FALSE])
  rownames(adj_mat) <- adj_dt[[gene_col]]
  storage.mode(adj_mat) <- "double"
  expr_adj <- adj_mat
}

# ---------- 안전 저장 함수 ----------
save_png <- function(path, plot, width_px = 1800, height_px = 1400, res = 200) {
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(filename = path, width = width_px, height = height_px,
                  units = "px", res = res)
  } else {
    grDevices::png(filename = path, width = width_px, height = height_px,
                   units = "px", res = res, type = "cairo")
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  print(plot)
}

# ---------- PCA 유틸 ----------
pca_df <- function(X, meta) {
  stopifnot(is.matrix(X), !is.null(colnames(X)))
  ids_meta <- as.character(meta$id_norm)
  ids_mat  <- colnames(X)
  ids_keep <- intersect(ids_mat, ids_meta)
  if (length(ids_keep) < 3L) stop("PCA 공통 샘플 < 3")
  ord <- ids_meta[ids_meta %in% ids_keep]
  X2  <- X[, ord, drop = FALSE]
  pc  <- prcomp(t(X2), center = TRUE, scale. = FALSE)
  varexp <- (pc$sdev^2) / sum(pc$sdev^2)
  df <- as.data.table(pc$x[, 1: min(10, ncol(pc$x)), drop = FALSE])
  df[, id_norm := ord]
  m2 <- as.data.table(meta)[id_norm %chin% ord]
  setkey(m2, id_norm); setkey(df, id_norm)
  df <- m2[df]
  list(df = df, varexp = varexp, order_ids = ord)
}

plot_one <- function(pca_obj, var, title_prefix) {
  dt <- copy(pca_obj$df)
  if (!var %in% names(dt)) { logmsg("[PCA] 변수 누락: %s (skip)", var); return(NULL) }
  if (is.numeric(dt[[var]])) {
    ggplot(dt, aes(PC1, PC2, color = .data[[var]])) +
      geom_point(alpha = 0.9, size = 2) + theme_bw() +
      labs(title = sprintf("%s — color: %s", title_prefix, var), color = var)
  } else {
    dt[[var]] <- as.factor(dt[[var]])
    ggplot(dt, aes(PC1, PC2, color = .data[[var]])) +
      geom_point(alpha = 0.9, size = 2) + theme_bw() +
      labs(title = sprintf("%s — color: %s", title_prefix, var), color = var)
  }
}

# ---------- 대상 변수 ----------
batch_factors <- c("phase","hospital","gender")
keep_numeric  <- c("basophil_perc","eosinophil_perc","fev1_fvc",
                   "lymphocyte_perc","monocyte_perc","neutrophil_perc")
all_vars <- c(batch_factors, keep_numeric)

# ---------- PCA (Before/After) ----------
meta_use <- as.data.table(meta_dt_clean)
p_before <- pca_df(expr_vst, meta_use)
lab_before <- sprintf("PCA (Before)  PC1 %.1f%%, PC2 %.1f%%",
                      100*p_before$varexp[1], 100*p_before$varexp[2])

if (has_after) {
  p_after <- pca_df(expr_adj, meta_use)
  lab_after <- sprintf("PCA (After)   PC1 %.1f%%, PC2 %.1f%%",
                       100*p_after$varexp[1], 100*p_after$varexp[2])
}

# 설명분산 TSV(선택)
var_dt <- data.table(
  state = rep(c("Before", if (has_after) "After"), each = 2L)[1:(if (has_after) 4 else 2)],
  PC    = rep(c("PC1","PC2"), times = if (has_after) 2 else 1),
  var_explained = c(p_before$varexp[1:2], if (has_after) p_after$varexp[1:2] else NULL)
)
fwrite(var_dt, file.path(qc_dir, "06_pca_variance.tsv"), sep = "\t", quote = FALSE)

# 변수별 저장 루프
for (v in all_vars) {
  g1 <- plot_one(p_before, v, lab_before)
  if (!is.null(g1)) {
    f1 <- file.path(pca_dir, sprintf("05_pca_by_%s_before.png", v))
    save_png(f1, g1); logmsg("저장: %s", f1)
  }
  if (has_after) {
    g2 <- plot_one(p_after, v, lab_after)
    if (!is.null(g2)) {
      f2 <- file.path(pca_dir, sprintf("05_pca_by_%s_after.png", v))
      save_png(f2, g2); logmsg("저장: %s", f2)
    }
  }
}

# ---------- RLE (Before/After) ----------
rle_long <- function(mat, tag) {
  gm <- rowMedians(mat, na.rm = TRUE)
  rle <- sweep(mat, 1, gm, FUN = "-")
  dt  <- as.data.table(rle)
  dt[, gene := rownames(mat)]
  long <- melt(dt, id.vars = "gene", variable.name = "id_norm", value.name = "rle")
  long[, state := tag]
  long
}
rle_b <- rle_long(expr_vst, "Before")
if (has_after) rle_a <- rle_long(expr_adj, "After")

rle_all <- if (has_after) rbind(rle_b, rle_a, use.names = TRUE) else rle_b
# 샘플 순서 고정
order_ids <- p_before$order_ids
rle_all[, id_norm := factor(id_norm, levels = order_ids)]

g_rle <- ggplot(rle_all, aes(id_norm, rle)) +
  geom_boxplot(outlier.shape = NA) +
  facet_wrap(~state, ncol = 1, scales = "free_y") +
  theme_bw() +
  labs(title = "RLE Before/After batch correction",
       x = "Sample", y = "Relative Log Expression") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

save_png(file.path(qc_dir, "06_rle_before_after.png"), g_rle,
         width_px = max(1200, length(order_ids) * 120), height_px = 1600, res = 200)

logmsg("Step 6-QC 완료.")



