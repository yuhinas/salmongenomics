setwd("/Users/weiren/Desktop/2024lengthTrans/624/")
###############################################################################
## 0. 套件、共用函式、資料
###############################################################################
library(tidyverse)
library(dplyr)
theme_set(theme_bw())
# 定義校正後的bin函數，將>300改為>350
bin_corrected <- function(x){                   
  idx <- x > (350/1.33)  # 約263.2
  lb  <- floor(x/(50/1.33))*(50/1.33)  # 約37.6的倍數
  out <- paste0(round(lb,1), "-", round(lb+(50/1.33),1))
  out[idx] <- ">263.2"  # 約350/1.33
  out
}

#—— 讀檔：直接指定欄型 & 篩掉異常小值 -----------------
Masu <- read.csv("Masu_data20240526.csv",
                 colClasses = c(Total_Length = "character")) %>%
  mutate(Total_Length = as.numeric(Total_Length)) %>%   # 正確轉換
  filter(site != "R1", !is.na(Total_Length), Total_Length >= 50)

Snk  <- read.csv("masu salmon.snorkel624.csv")

# 浮潛體長校正（除以1.33）
Snk <- Snk %>%
  mutate(
    corrected_minimum = minimum / 1.33,
    corrected_maximum = maximum / 1.33
  )
###################################
# 使用校正後的bin標準計算比例係數
#################################
ratio_tbl_prop <- (function(){
  elect <- Masu %>% 
    filter(
      Stream == "HO",
      year   == 2024,
      !is.na(Total_Length),
      (
        (site == "W1"  & Group %in% c(1, 2)) |  # W1：Group 1 或 2
          (site == "Sun" & Group == 1)        |    # Sun：Group 1
          (site == "S1"  & Group == 1)        |    # S1：Group 1
          (site == "C1"  & Group == 1)             # C1：Group 1
      )
    )
  snk   <- Snk  %>% filter(stream=="HO", year==2024,month %in% c(11,12), !is.na(corrected_minimum), !is.na(corrected_maximum))
  # 電捕數據使用校正後的bin劃分
  electro_counts <- elect %>% 
    mutate(bin = bin_corrected(Total_Length)) %>% 
    count(bin, name="electro_n")
  
  # 校正後的浮潛數據也使用相同的bin劃分
  snorkel_counts <- snk %>% 
    mutate(bin = bin_corrected(corrected_minimum)) %>%
    count(bin, wt=Numbers, name="snorkel_n")
  
  # 計算總數
  total_electro <- sum(electro_counts$electro_n)
  total_snorkel <- sum(snorkel_counts$snorkel_n)
  
  # 計算比例與校正係數
  full_join(
    electro_counts %>% 
      mutate(electro_prop = electro_n / total_electro),
    snorkel_counts %>% 
      mutate(snorkel_prop = snorkel_n / total_snorkel),
    by = "bin"
  ) %>%
    replace_na(list(electro_n=0, snorkel_n=0, electro_prop=0, snorkel_prop=0)) %>%
    filter(electro_n > 0) %>%  # 只留母體有樣本的bin
    mutate(
      # 避免除以零
      prop_ratio = ifelse(snorkel_prop > 0, 
                          electro_prop / snorkel_prop, 
                          1)  
    ) %>%
    dplyr::select(bin, prop_ratio)
})()
################################################################################
ratio_tbl_prop <- (function(){
  elect <- Masu %>% 
    filter(
      Stream == "HO",
      year   == 2024,
      !is.na(Total_Length))
  snk   <- Snk  %>% filter(stream=="HO", year==2024,month %in% c(11,12), !is.na(corrected_minimum), !is.na(corrected_maximum))
  # 電捕數據使用校正後的bin劃分
  electro_counts <- elect %>% 
    mutate(bin = bin_corrected(Total_Length)) %>% 
    count(bin, name="electro_n")
  
  # 校正後的浮潛數據也使用相同的bin劃分
  snorkel_counts <- snk %>% 
    mutate(bin = bin_corrected(corrected_minimum)) %>%
    count(bin, wt=Numbers, name="snorkel_n")
  
  # 計算總數
  total_electro <- sum(electro_counts$electro_n)
  total_snorkel <- sum(snorkel_counts$snorkel_n)
  
  # 計算比例與校正係數
  full_join(
    electro_counts %>% 
      mutate(electro_prop = electro_n / total_electro),
    snorkel_counts %>% 
      mutate(snorkel_prop = snorkel_n / total_snorkel),
    by = "bin"
  ) %>%
    replace_na(list(electro_n=0, snorkel_n=0, electro_prop=0, snorkel_prop=0)) %>%
    filter(electro_n > 0) %>%  # 只留母體有樣本的bin
    mutate(
      # 避免除以零
      prop_ratio = ifelse(snorkel_prop > 0, 
                          electro_prop / snorkel_prop, 
                          1)  
    ) %>%
    dplyr::select(bin, prop_ratio)
})()
# 使用比例校正方法調整浮潛數據
Snk2024_adj <- Snk %>%
  filter(!is.na(corrected_minimum), !is.na(corrected_maximum)) %>%
  mutate(bin = bin_corrected(corrected_minimum)) %>%  # 使用校正後的bin
  left_join(ratio_tbl_prop, by="bin") %>%  # 使用比例校正係數
  mutate(prop_ratio = replace_na(prop_ratio, 1),
         adj_count = ceiling(Numbers * prop_ratio))  # 注意這裡是乘法而非除法
long_snorkel<- Snk2024_adj %>% dplyr::select(year,stream, site, month,adj_count)
write.csv(long_snorkel,"long_snorkel_pair.csv")
##################################################################################
##################################################################################
# 使用數量對比校正方法調整浮潛數據（不使用比例校正）
##################################################################################
##################################################################################
ratio_tbl_direct <- (function(){
  elect <- Masu %>% 
    filter(
      Stream == "HO",
      year   == 2024,
      !is.na(Total_Length),
      (
        (site == "W1"  & Group %in% c(1, 2)) |  # W1：Group 1 或 2
          (site == "Sun" & Group == 1)        |    # Sun：Group 1
          (site == "S1"  & Group == 1)        |    # S1：Group 1
          (site == "C1"  & Group == 1)             # C1：Group 1
      )
    )
  snk   <- Snk  %>% filter(stream=="HO", year==2024,month %in% c(11,12), !is.na(corrected_minimum), !is.na(corrected_maximum))
  
  # 電捕數據使用校正後的bin劃分
  electro_counts <- elect %>% 
    mutate(bin = bin_corrected(Total_Length)) %>% 
    count(bin, name="electro_n")
  
  # 校正後的浮潛數據也使用相同的bin劃分
  snorkel_counts <- snk %>% 
    mutate(bin = bin_corrected(corrected_minimum)) %>%
    count(bin, wt=Numbers, name="snorkel_n")
  
  # 直接計算比例：電捕數 / 浮潛數
  full_join(
    electro_counts,
    snorkel_counts,
    by = "bin"
  ) %>%
    replace_na(list(electro_n=0, snorkel_n=0)) %>%
    filter(electro_n > 0) %>%  # 只留母體有樣本的bin
    mutate(
      # 避免除以零：當浮潛數為0時，使用1作為校正係數（不校正）
      ratio = ifelse(snorkel_n > 0, 
                     electro_n / snorkel_n, 
                     1)  
    ) %>%
    dplyr::select(bin, ratio)
})()

# 使用數量對比校正方法調整浮潛數據
Snk2024_adj <- Snk %>%
  filter(!is.na(corrected_minimum), !is.na(corrected_maximum)) %>%
  mutate(bin = bin_corrected(corrected_minimum)) %>%  # 使用校正後的bin
  left_join(ratio_tbl_direct, by="bin") %>%  # 使用數量對比校正係數
  mutate(ratio = replace_na(ratio, 1),
         adj_count = ceiling(Numbers * ratio))  # 使用乘法校正數量
##################################################################################
####################################################################################################################################################################
mother_pool <- bind_rows(
  Masu %>% filter(Stream=="CHI", year %in% 2021:2023, !is.na(Total_Length)) %>%
    mutate(pool_tag="CHI_01"),
  Masu %>% filter(Stream=="CHI", year==2024, !is.na(Total_Length)) %>%
    mutate(pool_tag="CHI_11"),
  Masu %>% filter(Stream=="HO",  year %in% 2021:2023, !is.na(Total_Length)) %>%
    mutate(pool_tag="HO_01"),
  Masu %>% filter(Stream=="HO",  year==2024, !is.na(Total_Length)) %>%
    mutate(pool_tag="HO_11_12")
)

Snk2024_adj <- Snk2024_adj %>%
  mutate(pool_tag = case_when(
    stream=="CHI" & month %in% c(1,7,10)  ~ "CHI_01",
    stream=="CHI" & month%in% c(6,11) ~ "CHI_11",
    stream=="HO"  & month==1  ~ "HO_01",
    stream=="HO"  & month %in% c(6,11,12) ~ "HO_11_12"))

rebuild <- function(snk_df, mother_df, seed=1){
  set.seed(seed)
  # 確保所有體長資料為數值型，並使用校正後的bin標準
  mother_df <- mother_df %>% 
    mutate(bin_m = bin_corrected(Total_Length),
           Total_Length = as.numeric(Total_Length))
  
  snk_df %>%
    rowwise() %>%
    mutate(sim_len = list({
      # 定義目標體長範圍和bin，使用校正後的體長
      target_bin <- bin_corrected(corrected_minimum)
      min_length <- corrected_minimum  # 使用校正後的最小值
      max_length <- corrected_maximum  # 使用校正後的最大值
      mid_length <- (min_length + max_length) / 2  # 使用校正後的中點作為參考
      
      # 打印區間信息以進行調試
      # print(paste("Processing fish with min_length:", min_length, "max_length:", max_length, "target_bin:", target_bin))
      
      # 強制檢查：確保區間值是合理的
      if(min_length > max_length) {
        temp <- min_length
        min_length <- max_length
        max_length <- temp
      }
      
      # 特殊處理大型魚 (>263.2mm，對應原始>350mm)
      if(min_length >= 263.2){
        # 直接從對應母體中找出大型魚
        possible_pool <- mother_df %>% 
          filter(pool_tag == pool_tag, Total_Length >= 263.2)
        
        # 如果母體中沒有足夠的大型魚，向下擴大範圍
        if(nrow(possible_pool) < 5){
          possible_pool <- mother_df %>%
            filter(pool_tag == pool_tag, Total_Length >= 150.4)  # 約200/1.33
        }
        
        # 若仍找不到適合的樣本，則使用所有溪流的大型魚
        if(nrow(possible_pool) < 5){
          possible_pool <- mother_df %>% filter(Total_Length >= 263.2)
        }
        
        # 從可能的池子中找出最接近目標範圍的樣本
        pool <- possible_pool %>%
          mutate(distance = abs(Total_Length - mid_length)) %>%
          arrange(distance) %>%
          slice_head(n = min(nrow(possible_pool), 30))  # 取最接近的30個樣本
      }
      # 特殊處理中型魚 (約112.8-263.2mm，對應原始150-350mm)
      else if(min_length >= 112.8 && max_length <= 263.2){
        # 嘗試從同一bin找樣本
        pool <- mother_df %>% 
          filter(pool_tag == pool_tag, bin_m == target_bin)
        
        # 若沒有足夠樣本，則擴大到±37.6mm範圍(約±50/1.33)
        if(nrow(pool) < 5){
          pool <- mother_df %>% 
            filter(pool_tag == pool_tag, 
                   abs(Total_Length - mid_length) <= 37.6)
        }
        
        # 若仍不足，則使用112.8-263.2mm範圍的所有樣本
        if(nrow(pool) < 5){
          pool <- mother_df %>% 
            filter(pool_tag == pool_tag,
                   Total_Length >= 112.8, Total_Length <= 263.2)
        }
      }
      # 特殊處理小型魚 (<112.8mm，對應原始<150mm)
      else {
        # 確保這是真正的小魚區間
        if(max_length < 112.8) {
          # 嘗試從同一bin找樣本
          pool <- mother_df %>% 
            filter(pool_tag == pool_tag, bin_m == target_bin)
          
          # 若沒有足夠樣本，則使用75.2-112.8mm範圍(約100-150/1.33)
          if(nrow(pool) < 5){
            pool <- mother_df %>% 
              filter(pool_tag == pool_tag,
                     Total_Length >= 75.2, Total_Length < 112.8)
          }
          
          # 若仍不足，則使用37.6-112.8mm範圍(約50-150/1.33)
          if(nrow(pool) < 5){
            pool <- mother_df %>% 
              filter(pool_tag == pool_tag,
                     Total_Length >= 37.6, Total_Length < 112.8)
          }
        } else {
          # 若最大值超過112.8，則視為混合區間，使用更保守的策略
          pool <- mother_df %>% 
            filter(pool_tag == pool_tag, 
                   Total_Length >= min_length, 
                   Total_Length <= max_length)
          
          # 若沒有足夠樣本，使用寬鬆條件
          if(nrow(pool) < 5){
            pool <- mother_df %>% 
              filter(pool_tag == pool_tag,
                     Total_Length >= min(min_length, 112.8), 
                     Total_Length <= max(max_length, 150.4))
          }
        }
      }
      
      # 最終安全檢查：確保有合適的樣本可供抽樣
      if(nrow(pool) < 2){
        # 根據目標體長範圍決定應該使用什麼樣的魚類
        if(min_length >= 263.2){
          # 當目標是大型魚時，使用所有可用的大型魚
          pool <- mother_df %>% 
            filter(Total_Length >= 150.4) %>%  # 約200/1.33
            arrange(desc(abs(263.2 - Total_Length)))
        } else if(min_length >= 112.8){
          # 當目標是中型魚時，使用所有可用的中型魚
          pool <- mother_df %>% 
            filter(Total_Length >= 112.8, Total_Length <= 263.2)
        } else {
          # 當目標是小型魚時，使用所有可用的小型魚
          pool <- mother_df %>% 
            filter(Total_Length >= 37.6, Total_Length < 112.8)
        }
      }
      
      # 確保有足夠樣本可供抽樣
      if(nrow(pool) == 0) {
        warning(paste("找不到合適的樣本池，使用全體數據。min:", min_length, "max:", max_length))
        # 絕對安全網：使用全體資料，但尊重最低體長限制
        pool <- mother_df
      }
      
      # 確保樣本池大小不超過實際數據量
      sample_size <- min(adj_count, nrow(pool) * 10)  # 避免抽樣量過大
      
      # 執行抽樣
      samples <- sample(pool$Total_Length, sample_size, replace = TRUE)
      
      # 確保所有樣本不低於觀察到的最小體長（校正後）
      samples[samples < min_length] <- min_length
      
      # 特殊處理：對於大型魚 (>263.2mm)，確保樣本不會小於150.4mm(約200/1.33)
      if(min_length >= 263.2){
        samples[samples < 150.4] <- 263.2
      } 
      # 確保小型魚不會被誤判為大型魚
      else if(max_length < 112.8) {
        # 對小魚，確保樣本不超過最大值
        samples[samples > max_length] <- max_length
        # 確保小魚不會被誤判為大型魚
        samples[samples > 112.8] <- 112.8
      }
      
      # 增加一個最終檢查，確保樣本都在合理範圍內
      min_allowed <- max(min_length, 37.6)  # 至少要大於校正後的50mm (37.6)
      max_allowed <- if(min_length >= 263.2) 450 else  # 大型魚可以到450mm
        if(min_length >= 112.8) 263.2 else  # 中型魚最大到263.2mm (350/1.33)
          112.8  # 小型魚最大到112.8mm (150/1.33)
      
      samples <- pmax(samples, min_allowed)
      samples <- pmin(samples, max_allowed)
      
      # 如果樣本數量不足，複製到達所需數量
      if(length(samples) < adj_count) {
        samples <- rep(samples, ceiling(adj_count / length(samples)))[1:adj_count]
      }
      
      samples
    })) %>%
    unnest(sim_len) %>%
    ungroup()
}

reconstructed <- Snk2024_adj %>%
  group_split(pool_tag) %>%
  purrr::map_dfr(\(df){
    tag <- unique(df$pool_tag)
    rebuild(df, mother_pool %>% filter(pool_tag==tag))
  })

reconstructed %>%
  summarise(min_len = min(sim_len, na.rm = TRUE),
            n_small  = sum(sim_len < 50, na.rm = TRUE),
            small_vals = list(sort(unique(sim_len[sim_len < 50]))))

###############################################################################
## 5. TL→FL 迴歸（可自行保留或略過）
###############################################################################
mod_FL_TL <- lm(fork_length ~ Total_Length,
                data=Masu %>% filter(!is.na(Total_Length), !is.na(fork_length)))
summary(mod_FL_TL )
recon_FL <- reconstructed %>% 
  mutate(fork_length = predict(mod_FL_TL,
                               newdata=data.frame(Total_Length=sim_len)))

# 儲存結果
write.csv(recon_FL,"reconstructed_lengths_FL_TL_2024_pair.csv")




#######################################################
# ratio_tbl_direct 包含 bin, ratio 等欄位
# 建議在Supplementary寫成表格Sx，檔名例如:
#######################################################
#write.csv(ratio_tbl_direct, "Supplementary_Table_Sx_DetectionRatio.csv", row.names = FALSE)

# 或直接在論文附錄中貼出該表格 (若篇幅許可)：
print(ratio_tbl_direct)

library(ggplot2)

## 1. 先備好「母體比例」——和 ratio_tbl_prop 同一批資料
############################################################
## 這段程式碼與你計算 ratio_tbl_prop 時幾乎相同，只是
## 把 electro_prop、snorkel_prop 保留下來，以便畫柱子
elect <- Masu %>% 
  filter(Stream == "HO", year == 2024, !is.na(Total_Length))

snk  <- Snk %>% 
  filter(stream == "HO", year == 2024, month %in% c(11, 12),
         !is.na(corrected_minimum), !is.na(corrected_maximum))

electro_counts <- elect %>% 
  mutate(bin = bin_corrected(Total_Length)) %>% 
  count(bin, name = "electro_n")

snorkel_counts <- snk %>% 
  mutate(bin = bin_corrected(corrected_minimum)) %>%
  count(bin, wt = Numbers, name = "snorkel_n")

total_electro  <- sum(electro_counts$electro_n)
total_snorkel  <- sum(snorkel_counts$snorkel_n)

prop_df <- full_join(
  electro_counts  %>% mutate(electro_prop  = electro_n  / total_electro),
  snorkel_counts  %>% mutate(snorkel_prop  = snorkel_n  / total_snorkel),
  by = "bin"
) %>% 
  replace_na(list(electro_prop = 0, snorkel_prop = 0)) %>% 
  filter(electro_prop > 0 | snorkel_prop > 0)         # 只留有資料的 bin

############################################################
## 2. 把 ratio_tbl_prop 併回來做一張畫圖用表
############################################################
plot_df <- prop_df %>% 
  left_join(ratio_tbl_prop, by = "bin") %>% 
  # 若某些 bin 沒有 snorkel 資料，prop_ratio 已在前面設 1；再保險一次
  replace_na(list(prop_ratio = 1))
plot_df <- plot_df %>%                     # ← 你前一步產生的資料
  mutate(
    # 取 bin 的「左端點」(75.2、112.8… ); 也可改用中點
    bin_left = as.numeric(str_extract(bin, "^[0-9.]+")),
    
    # 依左端點升冪，把 bin 變成 ordered  factor
    bin_ord  = factor(bin,
                      levels = bin[order(bin_left)],
                      ordered = TRUE)
  )

############################################################
## 3. 繪圖：電捕柱 (正) ‖ 浮潛柱 (負) + ratio 折線
############################################################
p_ratio <- ggplot(plot_df, aes(x = bin_ord)) +
  ## 電捕柱
  geom_col(aes(y =  electro_prop,
               fill = "Electrofishing"),
           width = 0.7, alpha = 0.8) +
  ## 浮潛柱（負值向下）
  geom_col(aes(y = -snorkel_prop,
               fill = "Snorkel"),
           width = 0.7, alpha = 0.8) +
  ## ratio 折線與點
  geom_line(aes(y = prop_ratio,
                colour = "Detection Ratio",
                group = 1),
            linewidth = 0.8) +
  geom_point(aes(y = prop_ratio,
                 colour = "Detection Ratio"),
             size = 1.8) +
  scale_y_continuous(
    name     = "Proportional frequency",
    labels   = scales::percent_format(accuracy = 1),
    sec.axis = sec_axis(~ ., name = "Electrofishing : Snorkel ratio")
  ) +
  scale_fill_manual(
    "",
    values = c("Electrofishing" = "#4C72B0",
               "Snorkel"        = "#DD8452")
  ) +
  scale_colour_manual(
    "",
    values = c("Detection Ratio" = "#333333")
  ) +
  labs(x = "Length bin (mm, corrected)") +
  theme_bw(base_size = 9) +
  theme(
    ##———移除網格線———
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    ##———細節微調———
    axis.text.x  = element_text(angle = 60, hjust = 1, vjust = 0.9),
    axis.ticks.length = unit(0.18, "cm"),
    legend.position   = "top",
    legend.key.height = unit(0.3, "cm"),
    legend.key.width  = unit(0.6, "cm")
  )

ggsave("SuppFig_DetectionRatio.pdf", p_ratio, width = 8, height = 4)
