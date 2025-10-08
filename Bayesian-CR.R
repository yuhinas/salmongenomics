###############################################
# 0. 載入套件
###############################################
library(dplyr)
library(tidyr)
###############################################
# 1. 讀取資料
###############################################
Masu_data <- read.csv("Masu_data20240526.csv")
Snorkel_data <- read.csv("reconstructed_lengths_FL_TL_2024_pair.csv")
# 檢查結構 (可自行開啟)
# str(Masu_data)
# str(Snorkel_data)

###############################################
# 2. 篩選 2024 年、HO 河川的捕撈資料，做 1000 次 bootstrap
###############################################
# 假設 Masu_data 裡有欄位: Year, Stream, Age, Fork.length
# 這裡只篩選出: 2024 年 + Stream=="HO" + Age/Fork.length 皆不為 NA
Masu_data_2024_CHI <- Masu_data %>%
  filter(site != "R1") %>%
  filter(Stream == "CHI") %>%
  filter(!is.na(Age), !is.na(fork_length))

# 檢查篩選後筆數
cat("2024年CHI河川樣本數:", nrow(Masu_data_2024_CHI), "\n")

set.seed(42)  # 為了結果可重現
bootstrap_rep <- 1000

# replicate() 產生一個 list，每個元素對應一次 bootstrap
bootstrap_samples <- replicate(
  n = bootstrap_rep,
  expr = {
    # 1) 按 Age 分組
    # 2) 以原本該年齡的樣本大小(n())做"有放回抽樣"
    # 3) 計算 Mean, SD
    #    (可視需求保留Min, Max, n等資訊)
    Masu_data_2024_CHI %>%
      group_by(Age) %>%
      sample_n(size = n(), replace = TRUE) %>%
      summarise(
        Mean = mean(fork_length),
        SD   = sd(fork_length),
        .groups = "drop"
      )
  },
  simplify = FALSE
)

###############################################
# 3. 定義「使用某次 replicate 的 (Age, Mean, SD) 來判定年齡」的函式
###############################################
# 這裡採用簡單的"最大似然"做法 => 先驗機率假設相等
# 若要加入先驗，請在 dnorm() 結果再乘上 prior(Age)
predict_age_by_replicate <- function(fish_length, replicate_df) {
  # replicate_df 預期欄位: Age, Mean, SD
  replicate_df <- replicate_df %>%
    mutate(prob = dnorm(fish_length, mean = Mean, sd = SD))
  
  best_age <- replicate_df %>%
    arrange(desc(prob)) %>%
    slice(1) %>%
    pull(Age)
  
  return(best_age)
}

###############################################
# 4. 篩選浮潛資料 & 定義目標 site, month
###############################################
# 假設 Snorkel_data 有欄位: site, month, fork_length
# 這裡要判定 11、12 月，地點為 S1, C1, W1, Sun

Snorkel_data <- Snorkel_data %>%
  filter(!is.na(site), !is.na(month), !is.na(fork_length))

target_sites <- c("Dam4", "Dam3", "Dam2", "Salmon")
target_months <- c(1,7,10,11,6)

# 我們將針對 (site in target_sites) x (month in target_months)
# 依序做年齡判定，再把結果儲存在一個清單

###############################################
# 5. 依照每個 site, month，在 1000 次 bootstrap 下做年齡判定
###############################################
all_site_month_results <- list()

for (st in target_sites) {
  for (mo in target_months) {
    
    # 篩出該 site & month
    subset_data <- Snorkel_data %>%
      filter(site == st, month == mo)
    
    # 若該組合沒有資料，跳過
    if (nrow(subset_data) == 0) {
      cat("Skipping site=", st, "month=", mo, " => no snorkel data\n")
      next
    }
    
    cat("\n===== 處理 site=", st, ", month=", mo, 
        ", 样本數:", nrow(subset_data), " =====\n")
    
    # 建立一個清單，用來存此 site-month 在每次 bootstrap 下的結果
    replicate_summaries <- vector("list", length = bootstrap_rep)
    
    # 進行 1000 次
    for (r in seq_len(bootstrap_rep)) {
      replicate_df <- bootstrap_samples[[r]]
      
      # 對 subset_data 中每條魚做預測
      local_df <- subset_data
      local_df$predicted_age <- sapply(
        local_df$fork_length,
        predict_age_by_replicate,
        replicate_df = replicate_df
      )
      
      # 算出年齡分佈 (Count, Prop)
      summary_df <- local_df %>%
        group_by(predicted_age) %>%
        summarise(Count = n(), .groups = "drop") %>%
        complete(predicted_age = 0:3, fill = list(Count = 0)) %>%
        mutate(Prop = Count / sum(Count)) %>%
        arrange(predicted_age)
      
      # 標示第r次 replicate
      summary_df$replicate_id <- r
      
      replicate_summaries[[r]] <- summary_df
    }
    
    # 合併 1000 次的結果
    site_month_combined <- bind_rows(replicate_summaries)
    
    # 註記該 site, month
    site_month_combined$site <- st
    site_month_combined$month <- mo
    
    # 存入大清單
    all_site_month_results[[paste(st, mo, sep="_")]] <- site_month_combined
  }
}

###############################################
# 6. 把全部 site-month 合併，並計算平均/變異/信賴區間
###############################################
CHI_all_results <- bind_rows(all_site_month_results)


###########################################################
# 2. 篩選 2024年、HO 河川的捕撈資料，並計算「先驗機率」
###########################################################
Masu_data_2024_HO <- Masu_data %>%
  filter(Stream == "HO") %>%
  filter(!is.na(Age), !is.na(fork_length))

cat("2024年HO河川樣本數:", nrow(Masu_data_2024_HO), "\n")

# 先計算先驗: 直接用該篩選後的樣本中，各年齡所佔比例
age_prior_df <- Masu_data_2024_HO %>%
  filter(year == 2024) %>%
  count(Age, name = "count") %>%
  mutate(prior = count / sum(count)) %>%
  dplyr::select(Age, prior)

cat("=== 先驗機率 (P(Age)) ===\n")
print(age_prior_df)

###########################################################
# 3. 做 1000 次 bootstrap，建立「(Age, Mean, SD)」估計
###########################################################
set.seed(42)
bootstrap_rep <- 1000

bootstrap_samples <- replicate(
  n = bootstrap_rep,
  expr = {
    Masu_data_2024_HO %>%
      group_by(Age) %>%
      sample_n(size = n(), replace = TRUE) %>%
      summarise(
        Mean = mean(fork_length),
        SD   = sd(fork_length),
        .groups = "drop"
      )
  },
  simplify = FALSE
)

###########################################################
# 4. 定義帶先驗的 Bayesian 判定函式
###########################################################
# 在真正的Bayes公式中:
# P(Age=i | Length=l) ∝ dnorm(l; Mean_i, SD_i) * P(Age=i)
# 這裡我們不需要在程式中除以「全部Age的總和」，
# 因為要比大小，誰的分子大就代表posterior較大。

predict_age_by_replicate <- function(fish_length, replicate_df, prior_df) {
  # replicate_df:  該次bootstrap的 Age, Mean, SD
  # prior_df:      各Age的 prior (來自 age_prior_df)
  
  # 先把 Age, Mean, SD 與 prior 做 join
  df_join <- replicate_df %>%
    left_join(prior_df, by = "Age")  # 加上一欄 prior
  
  # 計算  posterior ∝ likelihood (dnorm) × prior
  df_join <- df_join %>%
    mutate(
      likelihood = dnorm(fish_length, mean = Mean, sd = SD),
      posterior  = likelihood * prior  # 未標準化
    )
  
  # 選 posterior 最大的 Age
  best_age <- df_join %>%
    arrange(desc(posterior)) %>%
    slice(1) %>%
    pull(Age)
  
  return(best_age)
}

###########################################################
# 5. 篩選浮潛資料，設定目標 site, month
###########################################################
Snorkel_data <- Snorkel_data %>%
  filter(!is.na(site), !is.na(month), !is.na(fork_length))

target_sites <- c("S1", "C1", "W1", "Sun") 
target_months <- c(1,11, 12,6) 

###########################################################
# 6. 逐一 (site, month) 做 1000 次判定，並彙整結果
###########################################################
all_site_month_results <- list()

for (st in target_sites) {
  for (mo in target_months) {
    
    # 篩出該 site, month 資料
    subset_data <- Snorkel_data %>%
      filter(site == st, month == mo)
    
    # 若無資料，跳過
    if (nrow(subset_data) == 0) {
      cat("Skipping site=", st, "month=", mo, " => no snorkel data\n")
      next
    }
    
    cat("\n===== 處理 site=", st, ", month=", mo, 
        ", 樣本數:", nrow(subset_data), " =====\n")
    
    replicate_summaries <- vector("list", length = bootstrap_rep)
    
    for (r in seq_len(bootstrap_rep)) {
      replicate_df <- bootstrap_samples[[r]]
      
      # 預測
      local_df <- subset_data
      local_df$predicted_age <- sapply(
        local_df$fork_length,
        predict_age_by_replicate,
        replicate_df = replicate_df,
        prior_df     = age_prior_df   # 在這裡把 prior 傳入
      )
      
      # 統計年齡組分
      summary_df <- local_df %>%
        group_by(predicted_age) %>%
        summarise(Count = n(), .groups = "drop") %>%
        complete(predicted_age = 0:3, fill = list(Count = 0)) %>%
        mutate(Prop = Count / sum(Count)) %>%
        arrange(predicted_age)
      
      summary_df$replicate_id <- r
      
      replicate_summaries[[r]] <- summary_df
    }
    
    # 合併 1000 次的結果
    site_month_combined <- bind_rows(replicate_summaries)
    
    site_month_combined$site  <- st
    site_month_combined$month <- mo
    
    all_site_month_results[[paste(st, mo, sep="_")]] <- site_month_combined
  }
}

# 整合所有 site-month
HO_all_results <- bind_rows(all_site_month_results)

####################################################################
#############Recruitment esimate - CHI##############################
####################################################################
library(FSA)   # chapmanRobson() 函式
library(magrittr) # 如果你使用 %>%


CHI_all_result_modified <- CHI_all_results %>%
  mutate(
    predicted_age = predicted_age + 1L,
    predicted_age = if_else(predicted_age >= 3L, 3L, predicted_age)
  ) %>%
  group_by(site, month, replicate_id, predicted_age) %>%
  summarise(
    Count = sum(Count, na.rm = TRUE),
    .groups = "drop"
  )

############################################################
## 假設資料框 df_filtered 具有:
##  site, month, replicate_id, predicted_age, Count
## 此程式將對每個 (site, month, replicate_id) 做一次 chapmanRobson
## 並提取 fit$est["Z","Estimate"] 與 fit$est["S","Estimate"]
############################################################
results_cr_CHI_mod <- CHI_all_result_modified %>%
  group_by(site, month, replicate_id) %>%
  do({
    tmp <- .
    
    # 偵錯訊息
    message("=== Checking group: site=", unique(tmp$site),
            ", month=", unique(tmp$month),
            ", replicate_id=", unique(tmp$replicate_id),
            ", nrow=", nrow(tmp))
    
    # 若該 group 沒有任何 row => 回傳一行 NA
    if(nrow(tmp) == 0) {
      message("Group is empty => Return NA in Z,S,Recruit")
      return(tibble(
        site         = unique(tmp$site),
        month        = unique(tmp$month),
        replicate_id = unique(tmp$replicate_id),
        Z = NA_real_,
        S = NA_real_,
        Recruit = NA_real_   # 新增一欄
      ))
    }
    
    # chapmanRobson tryCatch
    fit_result <- tryCatch({
      message("...Now calling chapmanRobson for this group")
      fit <- chapmanRobson(
        Count ~ predicted_age,
        data = tmp,
        type = "C",
        ages2use = 1:3  # 1~3 齡
      )
      
      # 取出 Z,S
      Z_val <- fit$est["Z", "Estimate"]
      S_val <- fit$est["S", "Estimate"]
      
      message("chapmanRobson SUCCESS => Z=", Z_val, ", S=", S_val)
      
      # 再做 log(Count) vs Age 的線性回歸：只含 age=1,2,3, Count>0
      # 外插到 age=0 => Recruit = exp(intercept)
      # 注意: 你若 0+ 不 fully recruited => 不放 0+ in regression
      tmp2 <- tmp %>% filter(predicted_age %in% 0:3, Count>0)
      if(nrow(tmp2) < 2) {
        # 無法做線性回歸 => Recruit=NA
        tibble(
          site         = unique(tmp$site),
          month        = unique(tmp$month),
          replicate_id = unique(tmp$replicate_id),
          Z = as.numeric(Z_val),
          S = as.numeric(S_val),
          Recruit = NA_real_
        )
      } else {
        fit_lm <- lm(log(Count) ~ predicted_age, data = tmp2)
        intercept <- coef(fit_lm)[1]
        rec_val <- exp(intercept)
        # recruit = e^(intercept)
        
        tibble(
          site         = unique(tmp$site),
          month        = unique(tmp$month),
          replicate_id = unique(tmp$replicate_id),
          Z = as.numeric(Z_val),
          S = as.numeric(S_val),
          Recruit = as.numeric(rec_val)
        )
      }
      
    }, error=function(e){
      message("chapmanRobson ERROR => ", e$message)
      # 如果 chapmanRobson 失敗 => 全 NA
      tibble(
        site         = unique(tmp$site),
        month        = unique(tmp$month),
        replicate_id = unique(tmp$replicate_id),
        Z=NA_real_,
        S=NA_real_,
        Recruit = NA_real_
      )
    })
    
    fit_result
  }) %>%
  ungroup()


####################################################################
###################Recruitment estimate- HO#########################
####################################################################
HO_all_results <-  HO_all_results %>% 
  mutate(
    # 把 12 月改成 11 月
    month = if_else(month == 12, 11L, month)
  )
HO_all_result_modified <- HO_all_results %>%
  mutate(
    predicted_age = predicted_age + 1L,
    predicted_age = if_else(predicted_age >= 3L, 3L, predicted_age)
  ) %>%
  group_by(site, month, replicate_id, predicted_age) %>%
  summarise(
    Count = sum(Count, na.rm = TRUE),
    .groups = "drop"
  )

## 假設資料框 df_filtered 具有:
##  site, month, replicate_id, predicted_age, Count
## 此程式將對每個 (site, month, replicate_id) 做一次 chapmanRobson
## 並提取 fit$est["Z","Estimate"] 與 fit$est["S","Estimate"]

results_cr_HO_mod <- HO_all_result_modified %>%
  group_by(site, month, replicate_id) %>%
  do({
    tmp <- .
    
    # 偵錯訊息
    message("=== Checking group: site=", unique(tmp$site),
            ", month=", unique(tmp$month),
            ", replicate_id=", unique(tmp$replicate_id),
            ", nrow=", nrow(tmp))
    
    # 若該 group 沒有任何 row => 回傳一行 NA
    if(nrow(tmp) == 0) {
      message("Group is empty => Return NA in Z,S,Recruit")
      return(tibble(
        site         = unique(tmp$site),
        month        = unique(tmp$month),
        replicate_id = unique(tmp$replicate_id),
        Z = NA_real_,
        S = NA_real_,
        Recruit = NA_real_   # 新增一欄
      ))
    }
    
    # chapmanRobson tryCatch
    fit_result <- tryCatch({
      message("...Now calling chapmanRobson for this group")
      fit <- chapmanRobson(
        Count ~ predicted_age,
        data = tmp,
        type = "C",
        ages2use = 1:3  # 1~3 齡
      )
      
      # 取出 Z,S
      Z_val <- fit$est["Z", "Estimate"]
      S_val <- fit$est["S", "Estimate"]
      
      message("chapmanRobson SUCCESS => Z=", Z_val, ", S=", S_val)
      
      # 再做 log(Count) vs Age 的線性回歸：只含 age=1,2,3, Count>0
      # 外插到 age=0 => Recruit = exp(intercept)
      # 注意: 你若 0+ 不 fully recruited => 不放 0+ in regression
      tmp2 <- tmp %>% filter(predicted_age %in% 1:3, Count>0)
      if(nrow(tmp2) < 2) {
        # 無法做線性回歸 => Recruit=NA
        tibble(
          site         = unique(tmp$site),
          month        = unique(tmp$month),
          replicate_id = unique(tmp$replicate_id),
          Z = as.numeric(Z_val),
          S = as.numeric(S_val),
          Recruit = NA_real_
        )
      } else {
        fit_lm <- lm(log(Count) ~ predicted_age, data = tmp2)
        intercept <- coef(fit_lm)[1]
        rec_val <- exp(intercept)
        # recruit = e^(intercept)
        
        tibble(
          site         = unique(tmp$site),
          month        = unique(tmp$month),
          replicate_id = unique(tmp$replicate_id),
          Z = as.numeric(Z_val),
          S = as.numeric(S_val),
          Recruit = as.numeric(rec_val)
        )
      }
      
    }, error=function(e){
      message("chapmanRobson ERROR => ", e$message)
      # 如果 chapmanRobson 失敗 => 全 NA
      tibble(
        site         = unique(tmp$site),
        month        = unique(tmp$month),
        replicate_id = unique(tmp$replicate_id),
        Z=NA_real_,
        S=NA_real_,
        Recruit = NA_real_
      )
    })
    
    fit_result
  }) %>%
  ungroup()