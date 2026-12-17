# Evaluate quantitative and binary scores
# Label the clinical endpoint as hyperuricaemia and retain the separate TPMI gout score.

## CHARLS PRS performance analysis
##
## Output:
## 1. Supplementary_PRS_binary_performance.tsv
## 2. Supplementary_PRS_quantitative_performance.tsv
##
## Binary:
##   OR per 1-SD PRS
##   PRS-only AUC
##   Covariate AUC
##   Covariate + PRS AUC
##   Delta AUC
##
## Quantitative:
##   standardized beta
##   Pearson r
##   covariate R2
##   covariate + PRS R2
##   Delta R2

## 0. Packages

library(data.table)
library(pROC)

## 1. Basic settings

## 文件目录
## 如果所有文件都在当前目录，保持 "."
data_dir  <- "."
score_dir <- "."

## covariate file
cov_file <- file.path(
    data_dir,
    "covariates_analysis.tsv"
)

## PCA file
pca_file <- file.path(
    data_dir,
    "covariate_pca.eigenvec"
)

## 是否使用 PCA
# Include principal components in the covariate model.
USE_PCA <- TRUE

## PCA 数量
N_PC <- 10

## 2. General file reader
##
## 支持：
## comma
## tab
## single/multiple spaces

read_table_auto <- function(file) {

    if (!file.exists(file)) {
        stop(
            "\nFile not found:\n",
            file,
            "\n"
        )
    }

    ## 优先 fread 自动判断分隔符
    x <- tryCatch(

        fread(
            file,
            sep = "auto",
            header = TRUE,
            strip.white = TRUE,
            data.table = TRUE,
            na.strings = c(
                "NA",
                "N/A",
                "NaN",
                ".",
                "",
                "-9",
                "-99",
                "-999"
            )
        ),

        error = function(e) NULL
    )

    ## fread 未正确识别时，
    ## 用任意 whitespace 再读一次
    if (is.null(x) || ncol(x) <= 1) {

        x <- as.data.table(

            read.table(
                file,
                header = TRUE,
                sep = "",
                quote = "",
                comment.char = "",
                check.names = FALSE,
                stringsAsFactors = FALSE,
                na.strings = c(
                    "NA",
                    "N/A",
                    "NaN",
                    ".",
                    "",
                    "-9",
                    "-99",
                    "-999"
                )
            )
        )
    }

    return(x)
}

## 3. Standardize ID column

standardize_id <- function(x) {

    candidate <- c(
        "IID",
        "#IID",
        "iid",
        "ID",
        "id",
        "sample",
        "sample_id",
        "SampleID",
        "BGI",
        "bgi"
    )

    hit <- candidate[
        candidate %in% names(x)
    ]

    if (length(hit) == 0) {

        stop(
            "\nCannot identify sample ID column.\n",
            "Available columns:\n",
            paste(
                names(x),
                collapse = ", "
            ),
            "\n"
        )
    }

    idcol <- hit[1]

    if (idcol != "IID") {
        setnames(
            x,
            idcol,
            "IID"
        )
    }

    x[, IID := as.character(IID)]

    return(x)
}

## 4. PRS reader
##
## 支持：
##
## PLINK:
## FID IID ALLELE_CT NAMED_ALLELE_DOSAGE_SUM SCORE1_AVG
##
## LDpred2:
## FID IID PRS PRS_std
##
## 优先级：
## SCORE1_AVG
## PRS
## PRS_std

read_prs <- function(file) {

    x <- read_table_auto(file)

    x <- standardize_id(x)

    ## PLINK
    if ("SCORE1_AVG" %in% names(x)) {

        score_col <- "SCORE1_AVG"

    ## LDpred2 raw PRS
    } else if ("PRS" %in% names(x)) {

        score_col <- "PRS"

    ## 如果只有标准化 PRS
    } else if ("PRS_std" %in% names(x)) {

        score_col <- "PRS_std"

    } else {

        ## 兼容 SCORE2_AVG 等情况
        possible <- grep(
            "^SCORE.*_AVG$",
            names(x),
            value = TRUE
        )

        if (length(possible) == 1) {

            score_col <- possible[1]

        } else {

            stop(
                "\nCannot identify PRS column in:\n",
                file,
                "\nAvailable columns:\n",
                paste(
                    names(x),
                    collapse = ", "
                ),
                "\n"
            )
        }
    }

    cat(
        "PRS:",
        basename(file),
        " --> ",
        score_col,
        "\n"
    )

    out <- x[
        ,
        .(
            IID,
            PRS = as.numeric(
                get(score_col)
            )
        )
    ]

    ## 删除 PRS missing
    out <- out[
        !is.na(PRS)
    ]

    if (anyDuplicated(out$IID)) {

        dup <- out[
            duplicated(IID),
            unique(IID)
        ]

        stop(
            "\nDuplicated IID in PRS file:\n",
            file,
            "\nExample duplicated IID:\n",
            paste(
                head(dup, 10),
                collapse = ", "
            ),
            "\n"
        )
    }

    return(out)
}

## 5. PCA reader

read_pca <- function(file) {

    if (!file.exists(file)) {

        stop(
            "\nPCA file not found:\n",
            file,
            "\n"
        )
    }

    ## 先尝试无表头读取
    x <- fread(
        file,
        header = FALSE,
        data.table = TRUE
    )

    if (ncol(x) < (2 + N_PC)) {

        stop(
            "\nPCA file has too few columns.\n",
            "Expected at least ",
            2 + N_PC,
            " columns.\n"
        )
    }

    ## 判断第一行是否其实是 header
    first_row <- as.character(
        unlist(x[1])
    )

    has_header <- any(
        grepl(
            "^IID$|^#IID$|^PC1$",
            first_row,
            ignore.case = TRUE
        )
    )

    if (has_header) {

        x <- fread(
            file,
            header = TRUE,
            data.table = TRUE
        )

        x <- standardize_id(x)

        pc_names <- paste0(
            "PC",
            1:N_PC
        )

        miss_pc <- setdiff(
            pc_names,
            names(x)
        )

        if (length(miss_pc) > 0) {

            stop(
                "\nMissing PCA columns:\n",
                paste(
                    miss_pc,
                    collapse = ", "
                ),
                "\n"
            )
        }

        x <- x[
            ,
            c(
                "IID",
                pc_names
            ),
            with = FALSE
        ]

    } else {

        ## PLINK eigenvec 常见格式：
        ## FID IID PC1 PC2 ...
        setnames(
            x,
            1:(2 + N_PC),
            c(
                "FID",
                "IID",
                paste0(
                    "PC",
                    1:N_PC
                )
            )
        )

        x[, IID := as.character(IID)]

        x <- x[
            ,
            c(
                "IID",
                paste0(
                    "PC",
                    1:N_PC
                )
            ),
            with = FALSE
        ]
    }

    ## PCA 转 numeric
    for (
        pc in paste0(
            "PC",
            1:N_PC
        )
    ) {

        x[
            ,
            (pc) := as.numeric(
                get(pc)
            )
        ]
    }

    if (anyDuplicated(x$IID)) {

        stop(
            "\nDuplicated IID in PCA file.\n"
        )
    }

    return(x)
}

## 6. Helper: phenotype column matching

normalize_name <- function(x) {

    toupper(
        gsub(
            "[^A-Za-z0-9]",
            "",
            x
        )
    )
}

find_pheno_column <- function(
    x,
    aliases
) {

    nm <- normalize_name(
        names(x)
    )

    aa <- normalize_name(
        aliases
    )

    ii <- which(
        nm %in% aa
    )

    if (length(ii) == 1) {

        return(
            names(x)[ii]
        )
    }

    if (length(ii) > 1) {

        stop(
            "\nMultiple phenotype columns matched:\n",
            paste(
                names(x)[ii],
                collapse = ", "
            ),
            "\n"
        )
    }

    stop(
        "\nCannot find phenotype column.\n",
        "Expected one of:\n",
        paste(
            aliases,
            collapse = ", "
        ),
        "\n\nAvailable columns:\n",
        paste(
            names(x),
            collapse = ", "
        ),
        "\n"
    )
}

## 7. Helper: confidence interval formatter

fmt_ci <- function(
    est,
    low,
    high,
    digits = 3
) {

    if (
        any(
            is.na(
                c(
                    est,
                    low,
                    high
                )
            )
        )
    ) {

        return(NA_character_)
    }

    sprintf(
        paste0(
            "%.",
            digits,
            "f (%.",
            digits,
            "f–%.",
            digits,
            "f)"
        ),
        est,
        low,
        high
    )
}

## 8. AUC function

get_auc <- function(
    y,
    pred
) {

    rr <- roc(
        response = y,
        predictor = pred,
        levels = c(
            0,
            1
        ),
        direction = "<",
        quiet = TRUE
    )

    aa <- as.numeric(
        auc(rr)
    )

    ci <- tryCatch(

        as.numeric(
            ci.auc(
                rr,
                method = "delong"
            )
        ),

        error = function(e) {
            c(
                NA_real_,
                NA_real_,
                NA_real_
            )
        }
    )

    return(
        list(
            auc = aa,
            lower = ci[1],
            upper = ci[3],
            roc = rr
        )
    )
}

## 9. Read covariates

cov <- read_table_auto(
    cov_file
)

cov <- standardize_id(
    cov
)

required_cov <- c(
    "IID",
    "Age",
    "Gender",
    "Smoke_status",
    "BMI"
)

miss_cov <- setdiff(
    required_cov,
    names(cov)
)

if (length(miss_cov) > 0) {

    stop(
        "\nMissing covariates:\n",
        paste(
            miss_cov,
            collapse = ", "
        ),
        "\n"
    )
}

cov <- cov[
    ,
    .(
        IID,
        Age,
        Gender,
        Smoke_status,
        BMI
    )
]

cov[
    ,
    Age := as.numeric(Age)
]

cov[
    ,
    BMI := as.numeric(BMI)
]

## categorical covariates
cov[
    ,
    Gender := factor(Gender)
]

cov[
    ,
    Smoke_status := factor(
        Smoke_status
    )
]

## 10. Add PCA

if (USE_PCA) {

    pca <- read_pca(
        pca_file
    )

    base_cov <- merge(
        cov,
        pca,
        by = "IID",
        all = FALSE
    )

    pc_terms <- paste0(
        "PC",
        1:N_PC
    )

} else {

    base_cov <- copy(cov)

    pc_terms <- character(0)
}

## Covariates used in regression

covariate_terms <- c(
    "Age",
    "Gender",
    "Smoke_status",
    "BMI",
    pc_terms
)

cat(
    "\nCovariates used:\n",
    paste(
        covariate_terms,
        collapse = " + "
    ),
    "\n\n"
)

##
## PART A
## Binary disease PRS performance
##

## 11. Binary disease mapping

disease_map <- data.table(

    Trait = c(
        "Hyperuricaemia",
        "Asthma",
        "CAD",
        "Hypertension",
        "T2D"
    ),

    pheno_file = c(
        "binary_traits.tsv",
        "disease_traits.tsv",
        "disease_traits.tsv",
        "binary_traits.tsv",
        "binary_traits.tsv"
    ),

    pheno_col = c(
        "UA_h",
        "Cdisease_16",
        "Cdisease_7",
        "Hypertension",
        "Diabetes"
    ),

    score_file = c(
        "gout_ldpred2_performance.tsv",
        "asthma_prscsx.tsv",
        "cad_prscsx.tsv",
        "hypertension_ldpred2_performance.tsv",
        "t2d_ldpred2_performance.tsv"
    )
)

## 12. Binary analysis function

analyse_binary <- function(
    trait,
    pheno_file,
    pheno_col,
    score_file
) {

    cat(
        "\n========================================\n"
    )

    cat(
        "Binary trait:",
        trait,
        "\n"
    )

    cat(
        "========================================\n"
    )

    ## phenotype

    phenotype_path <- file.path(
        data_dir,
        pheno_file
    )

    pheno <- read_table_auto(
        phenotype_path
    )

    pheno <- standardize_id(
        pheno
    )

    if (
        !(pheno_col %in% names(pheno))
    ) {

        stop(
            "\nPhenotype column ",
            pheno_col,
            " not found in ",
            pheno_file,
            "\nAvailable columns:\n",
            paste(
                names(pheno),
                collapse = ", "
            ),
            "\n"
        )
    }

    pheno <- pheno[
        ,
        .(
            IID,
            Outcome = as.numeric(
                get(pheno_col)
            )
        )
    ]

    ## PRS

    score <- read_prs(

        file.path(
            score_dir,
            score_file
        )
    )

    ## merge

    dat <- Reduce(

        function(x, y) {

            merge(
                x,
                y,
                by = "IID",
                all = FALSE
            )
        },

        list(
            pheno,
            score,
            base_cov
        )
    )

    ## only 0/1 phenotype

    dat <- dat[
        Outcome %in% c(
            0,
            1
        )
    ]

    vars_needed <- c(
        "Outcome",
        "PRS",
        covariate_terms
    )

    dat <- dat[
        complete.cases(
            dat[
                ,
                ..vars_needed
            ]
        )
    ]

    ## PRS standardization
    ##
    ## 在真正进入模型的 complete-case 样本中重新 Z-score

    dat[
        ,
        PRS_z := as.numeric(
            scale(PRS)
        )
    ]

    if (
        any(
            !is.finite(
                dat$PRS_z
            )
        )
    ) {

        stop(
            "\nPRS standardization failed for ",
            trait,
            "\n"
        )
    }

    n_total <- nrow(dat)

    n_case <- sum(
        dat$Outcome == 1
    )

    n_ctrl <- sum(
        dat$Outcome == 0
    )

    cat(
        "Complete-case N:",
        n_total,
        "\n"
    )

    cat(
        "Cases:",
        n_case,
        "\n"
    )

    cat(
        "Controls:",
        n_ctrl,
        "\n"
    )

    if (
        n_case < 5 ||
        n_ctrl < 5
    ) {

        stop(
            "\nToo few cases or controls for ",
            trait,
            "\n"
        )
    }

    ## Model 1
    ## PRS only

    fit_prs <- glm(
        Outcome ~ PRS_z,
        data = dat,
        family = binomial()
    )

    ## Model 2
    ## Covariates

    cov_formula <- as.formula(

        paste(
            "Outcome ~",
            paste(
                covariate_terms,
                collapse = " + "
            )
        )
    )

    fit_cov <- glm(
        cov_formula,
        data = dat,
        family = binomial()
    )

    ## Model 3
    ## Covariates + PRS

    full_formula <- as.formula(

        paste(
            "Outcome ~ PRS_z +",
            paste(
                covariate_terms,
                collapse = " + "
            )
        )
    )

    fit_full <- glm(
        full_formula,
        data = dat,
        family = binomial()
    )

    ## OR per 1-SD PRS
    ##
    ## 来自完整调整模型

    coef_table <- summary(
        fit_full
    )$coefficients

    cc <- coef_table[
        "PRS_z",
        ,
        drop = FALSE
    ]

    beta <- cc[
        1,
        "Estimate"
    ]

    se <- cc[
        1,
        "Std. Error"
    ]

    p_prs <- cc[
        1,
        "Pr(>|z|)"
    ]

    OR <- exp(beta)

    OR_low <- exp(
        beta -
        1.96 * se
    )

    OR_high <- exp(
        beta +
        1.96 * se
    )

    ## Predicted probabilities

    pred_prs <- predict(
        fit_prs,
        type = "response"
    )

    pred_cov <- predict(
        fit_cov,
        type = "response"
    )

    pred_full <- predict(
        fit_full,
        type = "response"
    )

    ## AUC

    auc_prs <- get_auc(
        dat$Outcome,
        pred_prs
    )

    auc_cov <- get_auc(
        dat$Outcome,
        pred_cov
    )

    auc_full <- get_auc(
        dat$Outcome,
        pred_full
    )

    ## Delta AUC

    delta_auc <-
        auc_full$auc -
        auc_cov$auc

    ## DeLong test:
    ## covariate vs covariate + PRS

    p_delta_auc <- tryCatch(

        roc.test(
            auc_cov$roc,
            auc_full$roc,
            paired = TRUE,
            method = "delong"
        )$p.value,

        error = function(e) {
            NA_real_
        }
    )

    ## Output

    out <- data.table(

        Trait = trait,

        N = n_total,

        Cases = n_case,

        Controls = n_ctrl,

        OR_per_SD_PRS = OR,

        OR_lower95 = OR_low,

        OR_upper95 = OR_high,

        OR_95CI = fmt_ci(
            OR,
            OR_low,
            OR_high
        ),

        P_PRS = p_prs,

        AUC_PRS = auc_prs$auc,

        AUC_PRS_lower95 =
            auc_prs$lower,

        AUC_PRS_upper95 =
            auc_prs$upper,

        AUC_PRS_95CI = fmt_ci(
            auc_prs$auc,
            auc_prs$lower,
            auc_prs$upper
        ),

        AUC_covariate =
            auc_cov$auc,

        AUC_covariate_lower95 =
            auc_cov$lower,

        AUC_covariate_upper95 =
            auc_cov$upper,

        AUC_covariate_95CI =
            fmt_ci(
                auc_cov$auc,
                auc_cov$lower,
                auc_cov$upper
            ),

        AUC_covariate_PRS =
            auc_full$auc,

        AUC_covariate_PRS_lower95 =
            auc_full$lower,

        AUC_covariate_PRS_upper95 =
            auc_full$upper,

        AUC_covariate_PRS_95CI =
            fmt_ci(
                auc_full$auc,
                auc_full$lower,
                auc_full$upper
            ),

        Delta_AUC =
            delta_auc,

        P_Delta_AUC =
            p_delta_auc
    )

    return(out)
}

## 13. Run binary traits

binary_results_list <- vector(
    "list",
    nrow(disease_map)
)

for (
    i in seq_len(
        nrow(disease_map)
    )
) {

    binary_results_list[[i]] <-
        analyse_binary(

            trait =
                disease_map$Trait[i],

            pheno_file =
                disease_map$pheno_file[i],

            pheno_col =
                disease_map$pheno_col[i],

            score_file =
                disease_map$score_file[i]
        )
}

binary_results <- rbindlist(
    binary_results_list,
    fill = TRUE
)

## 14. Save binary results

fwrite(
    binary_results,
    "Supplementary_PRS_binary_performance.tsv",
    sep = "\t",
    quote = FALSE,
    na = "NA"
)

cat(
    "\n\n========== Binary PRS results ==========\n"
)

print(
    binary_results
)

##
## PART B
## Quantitative trait PRS performance
##

## 15. Quantitative phenotype aliases
##
## 程序会自动寻找对应列名

quant_alias <- list(

    ALT = c(
        "bl_alt"
    ),

    AST = c(
        "bl_ast"
    ),

    HDL = c(
        "bl_hdl",
        "HDLC",
        "HDL_C",
        "HDL-C"
    ),

    LDL = c(
        "bl_ldl",
        "LDLC",
        "LDL_C",
        "LDL-C"
    ),

    TBIL = c(
        "bl_tbil",
        "TB",
        "TotalBilirubin",
        "Total_Bilirubin",
        "Total bilirubin"
    ),

    TC = c(
        "bl_cho",
        "TotalCholesterol",
        "Total_Cholesterol",
        "Total cholesterol"
    ),

    UA = c(
        "bl_ua",
        "UricAcid",
        "Uric_Acid",
        "Uric acid",
        "SerumUrate",
        "Serum_Urate",
        "Urate"
    )
)

## 16. Quantitative mapping
##
## 当前假设实测 phenotype 都在 pheno_bi_cut1.csv
##
## 如果某个实际不在这个文件，
## 只修改对应 pheno_file 即可

quant_map <- data.table(

    Trait = c(
        "ALT",
        "AST",
        "HDL",
        "LDL",
        "TBIL",
        "TC",
        "UA"
    ),

    pheno_file = c(
        "quantitative_traits.tsv",
        "quantitative_traits.tsv",
        "quantitative_traits.tsv",
        "quantitative_traits.tsv",
        "quantitative_traits.tsv",
        "quantitative_traits.tsv",
        "quantitative_traits.tsv"
    ),

    score_file = c(
        "alt_ldpred2_performance.tsv",
        "ast_ldpred2_performance.tsv",
        "hdl_ldpred2_performance.tsv",
        "ldl_ldpred2_performance.tsv",
        "tbil_ldpred2_performance.tsv",
        "tc_ldpred2_performance.tsv",
        "ua_ldpred2_performance.tsv"
    )
)

## 17. Quantitative analysis function

analyse_quantitative <- function(
    trait,
    pheno_file,
    score_file
) {

    cat(
        "\n========================================\n"
    )

    cat(
        "Quantitative trait:",
        trait,
        "\n"
    )

    cat(
        "========================================\n"
    )

    ## phenotype

    pheno <- read_table_auto(

        file.path(
            data_dir,
            pheno_file
        )
    )

    pheno <- standardize_id(
        pheno
    )

    pheno_col <- find_pheno_column(
        pheno,
        quant_alias[[trait]]
    )

    cat(
        "Phenotype column:",
        pheno_col,
        "\n"
    )

    pheno <- pheno[
        ,
        .(
            IID,
            Phenotype =
                as.numeric(
                    get(pheno_col)
                )
        )
    ]

    ## PRS

    score <- read_prs(

        file.path(
            score_dir,
            score_file
        )
    )

    ## merge

    dat <- Reduce(

        function(x, y) {

            merge(
                x,
                y,
                by = "IID",
                all = FALSE
            )
        },

        list(
            pheno,
            score,
            base_cov
        )
    )

    ## complete cases

    vars_needed <- c(
        "Phenotype",
        "PRS",
        covariate_terms
    )

    dat <- dat[
        complete.cases(
            dat[
                ,
                ..vars_needed
            ]
        )
    ]

    ## remove infinite phenotype
    dat <- dat[
        is.finite(Phenotype) &
        is.finite(PRS)
    ]

    ## Standardization

    dat[
        ,
        PRS_z :=
            as.numeric(
                scale(PRS)
            )
    ]

    dat[
        ,
        Phenotype_z :=
            as.numeric(
                scale(Phenotype)
            )
    ]

    n_total <- nrow(dat)

    cat(
        "Complete-case N:",
        n_total,
        "\n"
    )

    if (n_total < 20) {

        stop(
            "\nToo few samples for ",
            trait,
            "\n"
        )
    }

    ## Pearson correlation
    ##
    ## raw phenotype vs PRS z-score
    ## r 与线性标准化无关

    cor_res <- cor.test(
        dat$PRS_z,
        dat$Phenotype_z,
        method = "pearson"
    )

    pearson_r <- as.numeric(
        cor_res$estimate
    )

    p_pearson <- cor_res$p.value

    ## Model 1
    ## Covariate only

    cov_formula <- as.formula(

        paste(
            "Phenotype_z ~",
            paste(
                covariate_terms,
                collapse = " + "
            )
        )
    )

    fit_cov <- lm(
        cov_formula,
        data = dat
    )

    ## Model 2
    ## Covariate + PRS

    full_formula <- as.formula(

        paste(
            "Phenotype_z ~ PRS_z +",
            paste(
                covariate_terms,
                collapse = " + "
            )
        )
    )

    fit_full <- lm(
        full_formula,
        data = dat
    )

    ## Standardized beta

    coef_table <- summary(
        fit_full
    )$coefficients

    cc <- coef_table[
        "PRS_z",
        ,
        drop = FALSE
    ]

    beta <- cc[
        1,
        "Estimate"
    ]

    se <- cc[
        1,
        "Std. Error"
    ]

    p_beta <- cc[
        1,
        "Pr(>|t|)"
    ]

    df_resid <- df.residual(
        fit_full
    )

    tcrit <- qt(
        0.975,
        df = df_resid
    )

    beta_low <-
        beta -
        tcrit * se

    beta_high <-
        beta +
        tcrit * se

    ## R2

    R2_cov <- summary(
        fit_cov
    )$r.squared

    R2_full <- summary(
        fit_full
    )$r.squared

    Delta_R2 <-
        R2_full -
        R2_cov

    ## Incremental PRS test

    incremental_test <- anova(
        fit_cov,
        fit_full
    )

    p_delta_r2 <-
        incremental_test$`Pr(>F)`[2]

    ## Output

    out <- data.table(

        Trait = trait,

        N = n_total,

        Beta_per_SD_PRS =
            beta,

        Beta_lower95 =
            beta_low,

        Beta_upper95 =
            beta_high,

        Beta_95CI =
            fmt_ci(
                beta,
                beta_low,
                beta_high
            ),

        P_Beta =
            p_beta,

        Pearson_r =
            pearson_r,

        P_Pearson =
            p_pearson,

        R2_covariate =
            R2_cov,

        R2_covariate_PRS =
            R2_full,

        Delta_R2 =
            Delta_R2,

        Delta_R2_percent =
            Delta_R2 * 100,

        P_Delta_R2 =
            p_delta_r2
    )

    return(out)
}

## 18. Run quantitative traits

quant_results_list <- vector(
    "list",
    nrow(quant_map)
)

for (
    i in seq_len(
        nrow(quant_map)
    )
) {

    quant_results_list[[i]] <-
        analyse_quantitative(

            trait =
                quant_map$Trait[i],

            pheno_file =
                quant_map$pheno_file[i],

            score_file =
                quant_map$score_file[i]
        )
}

quant_results <- rbindlist(
    quant_results_list,
    fill = TRUE
)

## 19. Save quantitative results

fwrite(
    quant_results,
    "Supplementary_PRS_quantitative_performance.tsv",
    sep = "\t",
    quote = FALSE,
    na = "NA"
)

cat(
    "\n\n======= Quantitative PRS results =======\n"
)

print(
    quant_results
)

## 20. Finish

cat(
    "\n========================================\n"
)

cat(
    "All analyses completed.\n"
)

cat(
    "Generated files:\n"
)

cat(
    "  Supplementary_PRS_binary_performance.tsv\n"
)

cat(
    "  Supplementary_PRS_quantitative_performance.tsv\n"
)

cat(
    "========================================\n"
)
