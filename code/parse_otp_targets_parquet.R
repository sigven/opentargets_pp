release <- '2026.12'

####---- GENE CROSSREF----####
gene_oncox <- list()
gene_oncox[['basic']] <- geneOncoX::get_basic(cache_dir = file.path(
  here::here(), "data"
))
gene_oncox[['gencode']] <- geneOncoX::get_gencode(cache_dir = file.path(
  here::here(), "data"
))

gene_xref <- dplyr::bind_rows(
  dplyr::inner_join(
    dplyr::select(gene_oncox[['basic']]$records, entrezgene, 
                  symbol, name, gene_biotype),
    dplyr::select(gene_oncox[['gencode']]$records$grch38, 
                  entrezgene, ensembl_gene_id),
    by = c("entrezgene")),
  dplyr::inner_join(
    dplyr::select(gene_oncox[['basic']]$records, 
                  entrezgene, symbol, name, gene_biotype),
    dplyr::select(gene_oncox[['gencode']]$records$grch37, 
                  entrezgene, ensembl_gene_id),
    by = c("entrezgene"))) |>
  dplyr::filter(!is.na(ensembl_gene_id)) |>
  dplyr::rename(target_genename = name,
                target_symbol2 = symbol,
                target_entrezgene = entrezgene,
                target_ensembl_gene_id = ensembl_gene_id) |>
  dplyr::select(target_genename, 
                target_symbol2, 
                target_entrezgene,
                target_ensembl_gene_id) |>
  dplyr::distinct()


####---- TARGETS ----####

basepath <- file.path(here::here(), "data", 
                      release, "target")
parquet_files <- sort(
  list.files(basepath, pattern = ".parquet", 
             all.files = T, full.names = T))

OT_target <- data.frame()

m <- 1
for(parquet_fname in parquet_files){
  cat(paste0('Chunk - ',m))
  cat('\n')
  target_data <- 
    arrow::read_parquet(parquet_fname)
  i <- 1
  
  while(i <= nrow(target_data)){
    target_item <- target_data[i,]
    
    df <- data.frame(
      'target_ensembl_gene_id' =  target_item$id,
      'target_name' = target_item$approvedName,
      'fname' = basename(parquet_fname),
      'idx' = i,
      stringsAsFactors = F)
    for(e in c('approvedSymbol',
               'biotype')){
      if(!is.null(target_item[[e]])){
        df[,e] <- target_item[[e]]
      }else{
        df[,e] <- NA
      }
    }
    
    df <- df |>
      dplyr::left_join(
        dplyr::select(
          gene_xref,
          target_ensembl_gene_id,
          target_entrezgene),
        by = c("target_ensembl_gene_id" = "target_ensembl_gene_id")
      )
    
    hgnc_id <- NA
    
    if (is.list(target_item$dbXrefs) && length(target_item$dbXrefs) > 0) {
      # Keep only non-empty data.frames
      dfs <- Filter(function(x) is.data.frame(x) && nrow(x) > 0, target_item$dbXrefs)
      
      if (length(dfs) > 0) {
        # Bind them together into one data.frame
        all_refs <- do.call(rbind, dfs)
        
        # Extract HGNC id if present
        if ("source" %in% names(all_refs) && "id" %in% names(all_refs)) {
          idx <- which(all_refs$source == "HGNC")
          if (length(idx) > 0) {
            hgnc_id <- all_refs$id[idx[1]]  # first match
          }
        }
      }
    }
    
    
    df$hgnc_id <- hgnc_id
    
    df <- df |>
      dplyr::rename(
        target_symbol = approvedSymbol,
        target_biotype = biotype)
    
    if(!is.null(target_item$functionDescriptions) &
       is.list(target_item$functionDescriptions)){
      df$function_description <- 
        paste(target_item$functionDescriptions[[1]], 
              collapse = "|")
      
      df$function_description <- stringr::str_replace(
        stringr::str_replace_all(
          df$function_description,
          "(ECO:[0-9]{1,}\\|(UniProtKB:[A-Z0-9]{1,}|PubMed:[0-9]{1,}))(, )?|ECO:[0-9]{1,}",
          ""
        ), "\\{\\}\\.$","")
      
    }else{
      df$function_description <- NA
    }
    
    df$cancer_hallmark_function_summary <- NA
    df$cancer_hallmark_role <- NA
    df$cancer_hallmark <- NA
    if(length(target_item$hallmarks) > 0){
      if(!is.null(target_item$hallmarks$cancerHallmarks) &
         is.data.frame(target_item$hallmarks$cancerHallmarks[[1]])){
        
        all_labels <- list()
        if(NROW(target_item$hallmarks$cancerHallmarks[[1]]) > 0){
          for(n in 1:nrow(target_item$hallmarks$cancerHallmarks[[1]])){
            hallmark_eitem <-
              target_item$hallmarks$cancerHallmarks[[1]][n,]
            
            # DEBUG
            #cat(names(hallmark_eitem), paste(df$target_symbol,m,i,sep=" - "), "\n")
            
            hallmark_eitem$promote <- FALSE
            hallmark_eitem$suppress <- FALSE
            
            if(!is.null(hallmark_eitem$impact) &
               !is.na(hallmark_eitem$impact)){
              if(hallmark_eitem$impact == "promotes"){
                hallmark_eitem$promote <- TRUE
              }
              if(hallmark_eitem$impact == "suppresses"){
                hallmark_eitem$suppress <- TRUE
              }
            }else{
              hallmark_eitem$suppress <- TRUE
            }
            label <- paste(
              hallmark_eitem$label,
              paste0("PROMOTE:", hallmark_eitem$promote),
              paste0("SUPPRESS:", hallmark_eitem$suppress),
              sep = "|")
            if(is.null(all_labels[[label]])){
              all_labels[[label]] <-
                paste(hallmark_eitem$pmid,
                      hallmark_eitem$description,
                      sep="%%%")
            }else{
              all_labels[[label]] <- paste(
                all_labels[[label]],
                paste(hallmark_eitem$pmid,
                      hallmark_eitem$description,
                      sep="%%%"),
                sep="&"
              )
            }
          }
          
          all_hallmark_entries <- c()
          if(length(all_labels) > 0){
            for(u in names(all_labels)){
              all_hallmark_entries <- c(
                all_hallmark_entries,
                paste0(u, "|",all_labels[[u]])
              )
              
            }
            df$cancer_hallmark <-
              paste(all_hallmark_entries,
                    collapse="@@@")
          }
        }
      }
      if(!is.null(target_item$hallmarks$attributes)){
        
        summary_found <- 0
        role_in_cancer <- c()
        function_summary <- c()
        if(NROW(target_item$hallmarks$attributes[[1]]) > 0){
          for(v in 1:nrow(target_item$hallmarks$attributes[[1]])){
            if(isTRUE(target_item$hallmarks$attributes[[1]][v,]$name ==
                      "function summary")){
              function_summary <- c(
                function_summary,
                stringr::str_trim(
                  target_item$hallmarks$attributes[[1]][v,]$description))
            }
            if(isTRUE(target_item$hallmarks$attributes[[1]][v,]$name ==
                      "role in cancer")){
              if(nchar(stringr::str_trim(
                target_item$hallmarks$attributes[[1]][v,]$description)) < 30){
                role_in_cancer <- c(
                  role_in_cancer,
                  stringr::str_trim(
                    target_item$hallmarks$attributes[[1]][v,]$description))
              }
            }
          }
        }
        if(length(function_summary) > 0){
          df$cancer_hallmark_function_summary <- 
            paste(function_summary, collapse = "|")
        }
        if(length(role_in_cancer) > 0){
          df$cancer_hallmark_role <- 
            paste(unique(sort(role_in_cancer)), collapse = "|")
          df$cancer_hallmark_role <- stringr::str_replace_all(
            df$cancer_hallmark_role,
            c("Oncogene" = "oncogene",
              "TSG" = "tsg")
          )
        }
      }
    }
    
    OT_target <- OT_target |>
      dplyr::bind_rows(df)
    
    i <- i + 1
  }
  m <- m + 1
}


####---- TARGET TRACTABILITY ----####
## As of the 2026.12 release, tractability no longer sits nested within the
## target parquet - it is its own dataset: one row per target x modality x
## category, with a boolean `value`. We collapse the TRUE categories per
## target/modality back into the same support string + category summary the
## old nested-struct code produced.

classify_tractability <- function(support){
  category <- "Unknown"
  if(stringr::str_detect(
    support,
    "Phase 1 Clinical|Approved Drug|Advanced Clinical")){
    category <- "Clinical_Precedence"
  }
  else if(stringr::str_detect(
    support,
    "UniProt loc high conf|GO CC high conf")){
    category <- "Predicted_Tractable_High_confidence"
  }
  else if(stringr::str_detect(
    support,
    "Structure with Ligand|High-Quality Ligand|High-Quality Pocker")){
    category <- "Discovery_Precedence"
  }
  else if(stringr::str_detect(
    support,
    "Med-Quality Pocket|Druggable Family")){
    category <- "Predicted_Tractable"
  }
  else if(stringr::str_detect(
    support,
    "UniProt loc med conf|UniProt SigP or TMHMM|Human Protein Atlas loc|GO CC med conf")){
    category <- "Predicted_Tractable_Medium_to_low_confidence"
  }
  category
}

tract_basepath <- file.path(here::here(), "data",
                            release, "target_tractability")
tract_parquet_files <- sort(
  list.files(tract_basepath, pattern = ".parquet",
             all.files = T, full.names = T))

OT_tractability_raw <- data.frame()

for(parquet_fname in tract_parquet_files){
  OT_tractability_raw <- OT_tractability_raw |>
    dplyr::bind_rows(arrow::read_parquet(parquet_fname))
}

OT_target_tractability <- OT_tractability_raw |>
  dplyr::filter(modality %in% c("SM", "AB", "PR"), value == TRUE) |>
  dplyr::group_by(target_ensembl_gene_id = targetId, modality) |>
  dplyr::summarise(
    support = paste(category, collapse = " <b>|</b> "),
    .groups = "drop") |>
  tidyr::pivot_wider(
    names_from = modality,
    values_from = support,
    names_glue = "{modality}_tractability_support")

for(t in c('SM','AB','PR')){
  col_support <- paste0(t, '_tractability_support')
  if(!col_support %in% names(OT_target_tractability)){
    OT_target_tractability[[col_support]] <- NA_character_
  }
  OT_target_tractability[[col_support]] <- dplyr::coalesce(
    OT_target_tractability[[col_support]], "")
  OT_target_tractability[[paste0(t,'_tractability_category')]] <-
    vapply(OT_target_tractability[[col_support]],
           classify_tractability, character(1))
}


# Remove duplicates
duplicate_symbols <- as.data.frame(
  OT_target |> 
  dplyr::group_by(target_symbol) |> 
  dplyr::summarise(n = dplyr::n()) |> 
  dplyr::filter(n > 1)
)

entries_for_removal <- duplicate_symbols |>
  dplyr::inner_join(OT_target) |>
  dplyr::filter(is.na(hgnc_id)) |>
  dplyr::select(target_ensembl_gene_id, target_symbol)


OT_target_clean <- OT_target |>
  dplyr::anti_join(entries_for_removal) |>
  dplyr::left_join(OT_target_tractability, by = "target_ensembl_gene_id") |>
  dplyr::mutate(
    dplyr::across(
      dplyr::ends_with("_tractability_support"),
      ~ dplyr::coalesce(., "")),
    dplyr::across(
      dplyr::ends_with("_tractability_category"),
      ~ dplyr::coalesce(., "Unknown"))
  ) |>
  dplyr::mutate(
    AB_tractability_category =
      factor(AB_tractability_category,
             levels = c("Clinical_Precedence",
                        "Predicted_Tractable_High_confidence",
                        "Predicted_Tractable_Medium_to_low_confidence",
                        "Unknown"))
  ) |>
  dplyr::mutate(
    SM_tractability_category =
      factor(SM_tractability_category,
             levels = c("Clinical_Precedence",
                        "Discovery_Precedence",
                        "Predicted_Tractable",
                        "Unknown"))
  )


####---- TARGET ESSENTIALITY ----####
## DepMap-derived gene essentiality per target (Open Targets `target_essentiality`).
## Each parquet row holds one Ensembl gene id with a nested `geneEssentiality`
## structure: an overall `isEssential` flag plus DepMap tissue-level `screens`
## with a per-cell-line `geneEffect` (Chronos/CERES; more negative = stronger
## dependency, < -0.5 ~ dependency). We collapse this to a per-target summary.

ess_basepath <- file.path(here::here(), "data",
                          release, "target_essentiality")
ess_parquet_files <- sort(
  list.files(ess_basepath, pattern = ".parquet",
             all.files = T, full.names = T))

OT_target_essentiality <- data.frame()

m <- 1
for(parquet_fname in ess_parquet_files){
  cat(paste0('Essentiality chunk - ', m))
  cat('\n')

  ess_data <- arrow::read_parquet(parquet_fname)

  ## schema change in 26.09: `id` -> `targetId`, and the `geneEssentiality`
  ## struct was flattened (`isEssential`, `depMapEssentiality` now at root)
  if("id" %in% names(ess_data)){
    ess_data <- dplyr::rename(ess_data, targetId = id)
  }
  if("geneEssentiality" %in% names(ess_data)){
    ess_data <- tidyr::unnest(
      ess_data, geneEssentiality, keep_empty = TRUE)
  }

  ess_summary <- ess_data |>
    tidyr::unnest(depMapEssentiality, keep_empty = TRUE) |>
    tidyr::unnest(screens, keep_empty = TRUE) |>
    ## the same gene/cell line pair may be listed more than once (identical
    ## values, seen in 26.12); count each cell line only once per gene
    dplyr::distinct(targetId, depmapId, .keep_all = TRUE) |>
    dplyr::group_by(target_ensembl_gene_id = targetId) |>
    dplyr::summarise(
      target_is_essential = any(isEssential %in% TRUE),
      depmap_n_cell_lines = sum(!is.na(geneEffect)),
      depmap_n_dependent_cell_lines = sum(geneEffect < -0.5, na.rm = TRUE),
      depmap_mean_gene_effect = ifelse(
        all(is.na(geneEffect)), NA_real_,
        round(mean(geneEffect, na.rm = TRUE), 4)),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      depmap_frac_dependent_cell_lines = ifelse(
        depmap_n_cell_lines > 0,
        round(depmap_n_dependent_cell_lines / depmap_n_cell_lines, 4),
        NA_real_)
    )

  OT_target_essentiality <- OT_target_essentiality |>
    dplyr::bind_rows(ess_summary)

  m <- m + 1
}

## one row per gene across chunks (genes are partitioned, but guard anyway)
OT_target_essentiality <- OT_target_essentiality |>
  dplyr::group_by(target_ensembl_gene_id) |>
  dplyr::summarise(
    target_is_essential = any(target_is_essential %in% TRUE),
    depmap_n_cell_lines = sum(depmap_n_cell_lines, na.rm = TRUE),
    depmap_n_dependent_cell_lines = sum(depmap_n_dependent_cell_lines, na.rm = TRUE),
    depmap_mean_gene_effect = ifelse(
      all(is.na(depmap_mean_gene_effect)), NA_real_,
      round(mean(depmap_mean_gene_effect, na.rm = TRUE), 4)),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    depmap_frac_dependent_cell_lines = ifelse(
      depmap_n_cell_lines > 0,
      round(depmap_n_dependent_cell_lines / depmap_n_cell_lines, 4),
      NA_real_)
  )

OT_target_clean <- OT_target_clean |>
  dplyr::left_join(OT_target_essentiality, by = "target_ensembl_gene_id") |>
  dplyr::mutate(
    target_is_essential = dplyr::coalesce(target_is_essential, FALSE)
  )



OT_essential <- OT_target_clean |>
  dplyr::filter(target_is_essential == TRUE) |>
  dplyr::select(target_ensembl_gene_id, target_symbol, target_name,
                depmap_n_cell_lines, depmap_n_dependent_cell_lines,
                depmap_mean_gene_effect, depmap_frac_dependent_cell_lines) |>
  dplyr::arrange(target_symbol)

readr::write_tsv(
  OT_essential,
  file = file.path(
    "output",
    paste0("opentargets_target_essential_",
           release,".tsv.gz")),
  na = "",
  quote = "none"
)

saveRDS(OT_target_clean,
        file = file.path(
          "output",
          paste0("opentargets_target_",
                 release,".rds")))

rm(OT_target_clean)
rm(OT_essential)
rm(target_data)

