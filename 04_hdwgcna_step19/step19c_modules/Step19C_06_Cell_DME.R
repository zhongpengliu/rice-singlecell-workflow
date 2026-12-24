# ============================================================
# Step 19C.06：hdWGCNA官方细胞层DME（探索性分析）
#
# 回答的问题：
# “一个组织或细胞类型中的细胞，其模块分数分布是否不同于其余细胞？”
#
# 这个模块不是论文组织差异的主统计分析。
# FindAllDMEs把每个细胞当作独立观测，没有建模Rep1/Rep2，
# 因而细胞数量很大时P值可能非常小，但这不能增加生物学重复数。
# 正式的组织DME结论应使用Step19C_05的样本层limma结果。
#
# 输入：
# alldata、metadata、MEs、hMEs、real_modules、WGCNA_NAME、RUN_CELL_DME
# 这些对象由Step19C_00_Prepare_inputs.R生成。
#
# 输出（RUN_CELL_DME为TRUE时）：
# 06_cell_DME/exploratory_cell_level_DME_tissue_MEs.csv/.rds
# 06_cell_DME/exploratory_cell_level_DME_tissue_hMEs.csv/.rds
# 06_cell_DME/exploratory_cell_level_DME_cell_type_MEs.csv/.rds
# 06_cell_DME/exploratory_cell_level_DME_cell_type_hMEs.csv/.rds
# 06_cell_DME/exploratory_cell_level_DME_group_sizes.csv
# 06_cell_DME/exploratory_cell_level_DME_all.rds
#
# FindAllDMEs当前实现中需要特别注意：
# 1. 每个组做“当前组 vs 其余所有细胞”的Wilcoxon检验。
# 2. 函数会去掉grey模块，并把所有负ME/hME截断成0。
# 3. avg_log2FC是在截断后的非负值上计算，不是原始ME均值差。
# 4. pct.1和pct.2只是截断后大于0的细胞比例，不是基因检出率。
# 5. DME检验模块分数，不检验模块连接度或网络是否保存。
# ============================================================

suppressPackageStartupMessages({
  library(hdWGCNA)
})

required_objects <- c(
  "alldata",
  "metadata",
  "MEs",
  "hMEs",
  "real_modules",
  "WGCNA_NAME",
  "RUN_CELL_DME",
  "ORGANS",
  "CELL_DME_DIR",
  "P_ADJUST_CUTOFF"
)

if (!all(vapply(required_objects, exists, logical(1)))) {
  stop("请先运行Step19C_00_Prepare_inputs.R")
}

# RUN_CELL_DME是总开关。
# FALSE时不加载或计算任何细胞层统计，只建立NULL结果供最终汇总模块使用。
# 每次运行先删除旧的“跳过原因”文本；若本次仍需跳过，会重新写入。
old_skip_files <- list.files(
  CELL_DME_DIR,
  pattern = "^exploratory_cell_level_DME_.*SKIPPED[.]txt$",
  full.names = TRUE
)

if (length(old_skip_files) > 0L) {
  unlink(old_skip_files)
}

if (!isTRUE(RUN_CELL_DME)) {
  # 本次明确关闭细胞DME时，移除同一目录中以前生成的细胞DME表，
  # 防止用户把旧CSV/RDS误认为当前运行结果。
  old_cell_dme_files <- list.files(
    CELL_DME_DIR,
    pattern = "^exploratory_cell_level_DME_.*[.](csv|rds)$",
    full.names = TRUE
  )

  if (length(old_cell_dme_files) > 0L) {
    unlink(old_cell_dme_files)
  }

  dme_cell_results <- NULL

  writeLines(
    "RUN_CELL_DME = FALSE；未运行细胞层探索性DME。",
    con = file.path(
      CELL_DME_DIR,
      "exploratory_cell_level_DME_SKIPPED.txt"
    )
  )

  # 即使主动跳过也保存NULL结果，使总入口和单模块运行都有明确记录。
  saveRDS(
    dme_cell_results,
    file.path(CELL_DME_DIR, "exploratory_cell_level_DME_all.rds")
  )

  cat("\nStep19C.06跳过：RUN_CELL_DME = FALSE\n")
} else {
  # ----------------------------------------------------------
  # 1. 检查FindAllDMEs将要使用的对象
  # ----------------------------------------------------------

  if (is.null(alldata@misc[[WGCNA_NAME]])) {
    stop("Seurat对象中没有hdWGCNA实验：", WGCNA_NAME)
  }

  # 某些hdWGCNA版本在hMEs缺失时，GetMEs(harmonized=TRUE)
  # 可能返回未经校正的MEs。因此必须直接检查对象内部的hMEs。
  if (is.null(alldata@misc[[WGCNA_NAME]]$hMEs)) {
    stop("Seurat对象中没有hMEs，不能运行hMEs细胞DME")
  }

  if (!setequal(rownames(metadata), colnames(alldata))) {
    stop("metadata行名与Seurat对象细胞barcode不一致")
  }

  if (!setequal(rownames(MEs), colnames(alldata)) ||
      !setequal(rownames(hMEs), colnames(alldata))) {
    stop("MEs/hMEs行名与Seurat对象细胞barcode不一致")
  }

  if (anyDuplicated(real_modules) || "grey" %in% real_modules) {
    stop("real_modules重复或错误包含grey")
  }

  # ----------------------------------------------------------
  # 2. 分别检查一种分组变量
  #
  # Seurat的Wilcoxon检验默认要求比较两边至少各有3个细胞。
  # tissue与cell_type分开检查、分开运行：
  # 一个稀有cell_type不会阻止tissue层探索分析，反之亦然。
  #
  # 函数返回valid=FALSE而不是立即stop。
  # 调用处会记录跳过原因，同时继续处理另一种分组变量。
  # ----------------------------------------------------------

  check_cell_dme_groups <- function(
    group_by,
    preferred_levels = NULL,
    min_cells = 3L
  ) {
    if (!group_by %in% colnames(metadata)) {
      return(list(
        valid = FALSE,
        reason = paste0("metadata缺少", group_by, "列"),
        group_levels = character(),
        group_summary = data.frame()
      ))
    }

    group_value <- as.character(metadata[[group_by]])

    if (anyNA(group_value) || any(trimws(group_value) == "")) {
      return(list(
        valid = FALSE,
        reason = paste0(group_by, "中存在NA或空字符串"),
        group_levels = character(),
        group_summary = data.frame()
      ))
    }

    observed_levels <- unique(group_value)

    if (!is.null(preferred_levels)) {
      if (!setequal(observed_levels, preferred_levels)) {
        return(list(
          valid = FALSE,
          reason = paste0(group_by, "水平与预期列表不一致"),
          group_levels = character(),
          group_summary = data.frame()
        ))
      }
      group_levels <- preferred_levels
    } else {
      # cell_type没有预设顺序，使用字母顺序使不同运行的CSV顺序稳定。
      group_levels <- sort(observed_levels)
    }

    if (length(group_levels) < 2L) {
      return(list(
        valid = FALSE,
        reason = paste0(group_by, "少于两个组，无法做一对其余比较"),
        group_levels = group_levels,
        group_summary = data.frame()
      ))
    }

    total_cells <- length(group_value)

    group_summary <- do.call(
      rbind,
      lapply(group_levels, function(group_name) {
        is_target <- group_value == group_name

        data.frame(
          group_by = group_by,
          group = group_name,
          n_target_cells = sum(is_target),
          n_rest_cells = sum(!is_target),
          n_target_samples = length(unique(metadata$sample[is_target])),
          n_rest_samples = length(unique(metadata$sample[!is_target])),
          stringsAsFactors = FALSE
        )
      })
    )
    rownames(group_summary) <- NULL

    too_small_target <- group_summary$group[
      group_summary$n_target_cells < min_cells
    ]
    too_small_rest <- group_summary$group[
      group_summary$n_rest_cells < min_cells
    ]

    problems <- character()

    if (length(too_small_target) > 0L) {
      problems <- c(
        problems,
        paste0(
          "目标组少于",
          min_cells,
          "个细胞：",
          paste(too_small_target, collapse = ", ")
        )
      )
    }

    if (length(too_small_rest) > 0L) {
      problems <- c(
        problems,
        paste0(
          "其余组少于",
          min_cells,
          "个细胞：",
          paste(too_small_rest, collapse = ", ")
        )
      )
    }

    list(
      valid = length(problems) == 0L,
      reason = paste(problems, collapse = "；"),
      group_levels = group_levels,
      group_summary = group_summary
    )
  }

  # ----------------------------------------------------------
  # 3. 整理FindAllDMEs结果
  #
  # 即使logfc.threshold=0、min.pct=0，某些Seurat版本仍可能不返回
  # 完全相同的模块集合。这里显式补齐“组 × 非grey模块”网格，
  # 未被实际检验的组合保留NA，并用tested列标记。
  #
  # 不直接使用FindAllDMEs(add_missing=TRUE)，因为部分hdWGCNA版本
  # 给补回行留下NA group，后续无法判断该行属于哪个比较。
  # ----------------------------------------------------------

  complete_dme_grid <- function(
    raw_result,
    group_levels,
    result_name
  ) {
    if (!is.data.frame(raw_result)) {
      raw_result <- as.data.frame(raw_result)
    }

    required_result_columns <- c("module", "group", "p_val")
    missing_result_columns <- setdiff(
      required_result_columns,
      colnames(raw_result)
    )

    if (length(missing_result_columns) > 0L) {
      stop(
        result_name,
        "结果缺少列：",
        paste(missing_result_columns, collapse = ", ")
      )
    }

    raw_result$module <- as.character(raw_result$module)
    raw_result$group <- as.character(raw_result$group)

    unexpected_modules <- setdiff(
      unique(raw_result$module),
      real_modules
    )
    unexpected_groups <- setdiff(
      unique(raw_result$group),
      group_levels
    )

    if (length(unexpected_modules) > 0L) {
      stop(
        result_name,
        "返回了预期外模块：",
        paste(unexpected_modules, collapse = ", ")
      )
    }

    if (length(unexpected_groups) > 0L) {
      stop(
        result_name,
        "返回了预期外分组：",
        paste(unexpected_groups, collapse = ", ")
      )
    }

    raw_key <- paste(
      raw_result$group,
      raw_result$module,
      sep = "\034"
    )

    if (anyDuplicated(raw_key)) {
      stop(result_name, "中同一个group-module组合重复")
    }

    expected_grid <- do.call(
      rbind,
      lapply(group_levels, function(group_name) {
        data.frame(
          group = group_name,
          module = real_modules,
          stringsAsFactors = FALSE
        )
      })
    )
    rownames(expected_grid) <- NULL

    expected_key <- paste(
      expected_grid$group,
      expected_grid$module,
      sep = "\034"
    )
    raw_index <- match(expected_key, raw_key)

    statistic_columns <- setdiff(
      colnames(raw_result),
      c("group", "module")
    )

    result <- cbind(
      expected_grid,
      raw_result[raw_index, statistic_columns, drop = FALSE]
    )
    rownames(result) <- NULL
    result$tested <- !is.na(result$p_val)

    result
  }

  # ----------------------------------------------------------
  # 4. 对一种MEs类型运行FindAllDMEs
  #
  # API容易写错的地方：
  # - 未校正MEs：features="MEs", harmonized=FALSE。
  # - Harmony后hMEs：features仍写"MEs", harmonized=TRUE。
  # - features="hMEs"不是FindAllDMEs支持的值。
  # ----------------------------------------------------------

  run_cell_dme <- function(
    group_by,
    group_check,
    harmonized,
    result_name
  ) {
    raw_result <- hdWGCNA::FindAllDMEs(
      alldata,
      group.by = group_by,
      features = "MEs",
      harmonized = harmonized,
      add_missing = FALSE,
      wgcna_name = WGCNA_NAME,
      test.use = "wilcox",
      only.pos = FALSE,
      logfc.threshold = 0,
      min.pct = 0,
      verbose = FALSE,
      # 官方默认值为0。负ME先被截断成0，因此某一组均值恰好为0时，
      # avg_log2FC可能为Inf。保留并标记这种情况，不静默改效应量定义。
      pseudocount.use = 0,
      min.cells.group = 3L
    )

    result <- complete_dme_grid(
      raw_result = raw_result,
      group_levels = group_check$group_levels,
      result_name = result_name
    )

    result$group_by <- group_by
    result$ME_type <- if (harmonized) {
      "hMEs_harmonized_by_tissue"
    } else {
      "MEs_unharmonized"
    }
    result$comparison <- paste0(
      result$group,
      " vs all other cells"
    )

    # 把每个比较实际包含的细胞数和sample数写进结果。
    # 这些列有助于提醒读者：细胞数不是生物学重复数。
    summary_index <- match(
      result$group,
      group_check$group_summary$group
    )
    result$n_target_cells <-
      group_check$group_summary$n_target_cells[summary_index]
    result$n_rest_cells <-
      group_check$group_summary$n_rest_cells[summary_index]
    result$n_target_samples <-
      group_check$group_summary$n_target_samples[summary_index]
    result$n_rest_samples <-
      group_check$group_summary$n_rest_samples[summary_index]

    # Seurat返回的p_val_adj是Bonferroni校正值，不是BH-FDR。
    # 为便于与样本层结果并排查看，另外计算组内及全部比较的BH-FDR；
    # 原始p_val_adj列保持不变，避免丢失官方输出。
    result$FDR_BH_within_group <- NA_real_

    for (group_name in group_check$group_levels) {
      tested_index <- which(
        result$group == group_name & !is.na(result$p_val)
      )

      if (length(tested_index) > 0L) {
        result$FDR_BH_within_group[tested_index] <- p.adjust(
          result$p_val[tested_index],
          method = "BH"
        )
      }
    }

    result$FDR_BH_global <- NA_real_
    all_tested <- which(!is.na(result$p_val))

    if (length(all_tested) > 0L) {
      result$FDR_BH_global[all_tested] <- p.adjust(
        result$p_val[all_tested],
        method = "BH"
      )
    }

    result$significant_within_group <- ifelse(
      is.na(result$FDR_BH_within_group),
      NA,
      result$FDR_BH_within_group < P_ADJUST_CUTOFF
    )
    result$significant_global <- ifelse(
      is.na(result$FDR_BH_global),
      NA,
      result$FDR_BH_global < P_ADJUST_CUTOFF
    )

    # Seurat版本不同，效应量列可能名为avg_log2FC、avg_logFC或avg_diff。
    # 这里只做非有限值检查，不修改官方计算出的效应量。
    effect_columns <- intersect(
      c("avg_log2FC", "avg_logFC", "avg_diff"),
      colnames(result)
    )

    if (length(effect_columns) > 0L) {
      effect_column <- effect_columns[1]
      effect_value <- result[[effect_column]]

      result$effect_is_finite <- ifelse(
        is.na(effect_value),
        NA,
        is.finite(effect_value)
      )

      nonfinite_tested <- which(
        !is.na(effect_value) & !is.finite(effect_value)
      )

      if (length(nonfinite_tested) > 0L) {
        warning(
          result_name,
          "有",
          length(nonfinite_tested),
          "个非有限效应量；这是pseudocount.use=0可能产生的官方行为"
        )
      }
    }

    first_columns <- c(
      "group_by",
      "group",
      "module",
      "ME_type",
      "comparison",
      "n_target_cells",
      "n_rest_cells",
      "n_target_samples",
      "n_rest_samples",
      "tested",
      "p_val",
      "p_val_adj",
      "FDR_BH_within_group",
      "FDR_BH_global",
      "significant_within_group",
      "significant_global",
      "effect_is_finite"
    )
    first_columns <- intersect(first_columns, colnames(result))

    result <- result[
      ,
      c(first_columns, setdiff(colnames(result), first_columns)),
      drop = FALSE
    ]

    write.csv(
      result,
      file.path(
        CELL_DME_DIR,
        paste0("exploratory_cell_level_DME_", result_name, ".csv")
      ),
      row.names = FALSE
    )

    saveRDS(
      result,
      file.path(
        CELL_DME_DIR,
        paste0("exploratory_cell_level_DME_", result_name, ".rds")
      )
    )

    result
  }

  # ----------------------------------------------------------
  # 5. 记录不能运行的一类分组
  #
  # 细胞DME本身是可选探索分析。
  # 若一种分组含少于3个细胞的组，只跳过该分组，并写明原因；
  # 另一种分组仍可正常运行。
  # ----------------------------------------------------------

  record_skipped_grouping <- function(group_by, reason) {
    message_text <- paste0(
      "跳过",
      group_by,
      "细胞层DME：",
      reason
    )

    warning(message_text)

    # 若本次因组太小而跳过，删除这个分组上一次留下的结果文件。
    old_group_files <- list.files(
      CELL_DME_DIR,
      pattern = paste0(
        "^exploratory_cell_level_DME_",
        group_by,
        "_(MEs|hMEs)[.](csv|rds)$"
      ),
      full.names = TRUE
    )

    if (length(old_group_files) > 0L) {
      unlink(old_group_files)
    }

    writeLines(
      message_text,
      con = file.path(
        CELL_DME_DIR,
        paste0(
          "exploratory_cell_level_DME_",
          group_by,
          "_SKIPPED.txt"
        )
      )
    )
  }

  # ----------------------------------------------------------
  # 6. tissue：组织内所有细胞 vs 其余组织所有细胞
  #
  # rest端由“细胞”加权，细胞较多的器官贡献更大。
  # 它不同于Step19C_05中每个其余器官等权的样本层对比。
  # ----------------------------------------------------------

  tissue_check <- check_cell_dme_groups(
    group_by = "tissue",
    preferred_levels = ORGANS,
    min_cells = 3L
  )

  if (tissue_check$valid) {
    dme_cell_tissue_MEs <- run_cell_dme(
      group_by = "tissue",
      group_check = tissue_check,
      harmonized = FALSE,
      result_name = "tissue_MEs"
    )

    # hMEs按tissue做过Harmony。
    # 这个结果仅表示Harmony后还剩多少组织信号，不是独立验证。
    dme_cell_tissue_hMEs <- run_cell_dme(
      group_by = "tissue",
      group_check = tissue_check,
      harmonized = TRUE,
      result_name = "tissue_hMEs"
    )
  } else {
    record_skipped_grouping("tissue", tissue_check$reason)
    dme_cell_tissue_MEs <- NULL
    dme_cell_tissue_hMEs <- NULL
  }

  # ----------------------------------------------------------
  # 7. cell_type：一种细胞类型 vs 其余所有细胞类型
  #
  # 如果某细胞类型主要存在于某一个器官，结果会混合细胞身份和器官来源。
  # 因此它只用于寻找候选模块，不能作为独立的组织或细胞类型因果证据。
  # ----------------------------------------------------------

  cell_type_check <- check_cell_dme_groups(
    group_by = "cell_type",
    preferred_levels = NULL,
    min_cells = 3L
  )

  if (cell_type_check$valid) {
    dme_cell_type_MEs <- run_cell_dme(
      group_by = "cell_type",
      group_check = cell_type_check,
      harmonized = FALSE,
      result_name = "cell_type_MEs"
    )

    dme_cell_type_hMEs <- run_cell_dme(
      group_by = "cell_type",
      group_check = cell_type_check,
      harmonized = TRUE,
      result_name = "cell_type_hMEs"
    )
  } else {
    record_skipped_grouping("cell_type", cell_type_check$reason)
    dme_cell_type_MEs <- NULL
    dme_cell_type_hMEs <- NULL
  }

  # 两类分组的细胞数和样本数放在一张审计表中。
  group_size_tables <- Filter(
    function(x) is.data.frame(x) && nrow(x) > 0L,
    list(
      tissue_check$group_summary,
      cell_type_check$group_summary
    )
  )

  if (length(group_size_tables) > 0L) {
    cell_dme_group_sizes <- do.call(rbind, group_size_tables)
    rownames(cell_dme_group_sizes) <- NULL

    write.csv(
      cell_dme_group_sizes,
      file.path(
        CELL_DME_DIR,
        "exploratory_cell_level_DME_group_sizes.csv"
      ),
      row.names = FALSE
    )
  } else {
    cell_dme_group_sizes <- data.frame()
  }

  dme_cell_results <- list(
    tissue_MEs = dme_cell_tissue_MEs,
    tissue_hMEs = dme_cell_tissue_hMEs,
    cell_type_MEs = dme_cell_type_MEs,
    cell_type_hMEs = dme_cell_type_hMEs
  )

  saveRDS(
    dme_cell_results,
    file.path(CELL_DME_DIR, "exploratory_cell_level_DME_all.rds")
  )

  cat("\nStep19C.06完成：hdWGCNA细胞层探索性DME\n")
  cat("这些结果不建模Rep1/Rep2，不能替代Step19C.05。\n")
}
