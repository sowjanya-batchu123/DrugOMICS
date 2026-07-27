

library(broom)
library(dplyr)
library(purrr)
library(stringr)





clean_metabolite_key <- function(x) {
  x %>%
    as.character() %>%
    str_replace_all("\u00A0", "") %>%          # Excel NBSP
    str_replace_all("[\u00B5\u03BC]", "u") %>% # µ/μ -> u (optional)
    str_to_lower() %>%
    str_replace_all("\\s+", "") %>%           # remove whitespace
    str_replace_all("[:/\\-()_]", "") %>% 
    str_replace("^x(?=\\d)", "") %>%  # remove : / - ( ) _
    str_replace_all("[^a-z0-9]", "")          # remove anything else
}


format_all_metabolite_labels <- function(x){
  out <- trimws(x)
  out[out == ""] <- NA_character_
  
  # ---- A) Clean underscore mess from exports ----
  out <- gsub("___+", "__", out)
  out <- gsub("__+", "__", out)
  out <- gsub("^__|__$", "", out)
  
  # ---- B) Lipid shorthand formatting ----
  # Cer__d18_1___16_0__  -> Cer(d18:1/16:0)
  out <- gsub("^([A-Za-z0-9]+)__?(d\\d+)_([0-9]+)__([0-9]+)_([0-9]+)$",
              "\\1(\\2:\\3/\\4:\\5)", out)
  
  # DG__16_0___18_1__ -> DG(16:0/18:1)
  out <- gsub("^([A-Za-z0-9]+)__?([0-9]+)_([0-9]+)__([0-9]+)_([0-9]+)$",
              "\\1(\\2:\\3/\\4:\\5)", out)
  
  # CE__18_1__ -> CE(18:1)
  out <- gsub("^(CE)__?([0-9]+)_([0-9]+)$", "\\1(\\2:\\3)", out)
  
  # PCaaC42_1 / PCaeC30_2 -> PCaaC(42:1)
  out <- gsub("^([A-Za-z]+C)([0-9]+)_([0-9]+)$", "\\1(\\2:\\3)", out)
  
  # NEW: SM__OH__C16_1  -> SM (OH) C16:1
  out <- gsub("^SM__OH__C([0-9]+)_([0-9]+)$",
              "SM (OH) C\\1:\\2", out)
  
  # C18_1 -> C(18:1)
  out <- gsub("^C([0-9]+)_([0-9]+)$", "C(\\1:\\2)", out)
  
  # 18_1 -> C(18:1)
  out <- gsub("^([0-9]+)_([0-9]+)$", "C(\\1:\\2)", out)
  
  # alpha_AAA -> α-AAA  (and keep other alpha_* readable)
  out <- gsub("^alpha[ -]?AAA$", "alpha-AAA", out, ignore.case = TRUE)
  out <- gsub("^alpha[ _-]", "alpha-", out, ignore.case = TRUE)
  
  out
}



run_drug_models_unadj <- function(data, drug_name, covariates, drug_cols) {
  
  # outcomes should be ONLY metabolites (exclude ALL drugs + covariates)
  outcomes <- setdiff(names(data), c(drug_cols, covariates))
  
  results_unadj <- map_dfr(outcomes, function(outcome) {
    
    formula_str <- paste(outcome, "~", paste(c(drug_name, covariates), collapse = " + "))
    model <- lm(as.formula(formula_str), data = data)
    
    tidy(model) %>%
      filter(term == drug_name) %>%
      mutate(
        Metabolite = outcome,
        Drug = drug_name
      )
  })
  
  results_unadj$p_adj <- p.adjust(results_unadj$p.value, method = "fdr")
  results_unadj
}

# loop function to run analysis on the metabolites~ alpha+age+sex+bmi
library(broom)
library(dplyr)
library(purrr)

run_alpha_models <- function(data, alpha_name, covariates, alpha_cols) {
  
  # outcomes should be ONLY metabolites exclude ALL drugs + covariates)
  outcomes <- setdiff(names(data), c(alpha_cols, covariates))
  
  results_alpha <- map_dfr(outcomes, function(outcome) {
    
    formula_str <- paste(outcome, "~", paste(c(alpha_name, covariates), collapse = " + "))
    model <- lm(as.formula(formula_str), data = data)
    
    tidy(model) %>%
      filter(term == alpha_name) %>%
      mutate(
        Metabolite = outcome,
        Alpha = alpha_name
      )
  })
  
  results_alpha$p_adj <- p.adjust(results_alpha$p.value, method = "fdr")
  results_alpha
}


library(broom)
library(dplyr)
library(purrr)

run_drug_models_adj <- function(data, covariates, drug_cols) {
  
  # metabolites = everything except drugs + covariates
  outcomes <- setdiff(names(data), c(drug_cols, covariates))
  
  results_adj <- map_dfr(outcomes, function(outcome) {
    
    formula_str <- paste(
      outcome, "~",
      paste(c(drug_cols, covariates), collapse = " + ")
    )
    
    model <- lm(as.formula(formula_str), data = data)
    
    tidy(model) %>%
      filter(term %in% drug_cols) %>%   # extract statin + betablocker
      mutate(
        Metabolite = outcome
      )
  })
  
  results_adj$p_adj <- p.adjust(results_adj$p.value, method = "fdr")
  
  results_adj
}





