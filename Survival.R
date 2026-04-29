library(data.table)
library(survival)
library(survminer)
library(ggplot2)
library(tidyr)
library(dplyr)

# 数据准备部分保持不变...
# [原有数据读取和预处理代码]

# 修改结果数据结构
survland.coxhr <- matrix(NA, nrow = nrow(gene_group), ncol = length(tumors), 
                        dimnames = list(gene_group$Symbol, tumors))
survland.coxp <- matrix(NA, nrow = nrow(gene_group), ncol = length(tumors),
                       dimnames = list(gene_group$Symbol, tumors))
survland.coxlow <- matrix(NA, nrow = nrow(gene_group), ncol = length(tumors),
                         dimnames = list(gene_group$Symbol, tumors))
survland.coxhigh <- matrix(NA, nrow = nrow(gene_group), ncol = length(tumors),
                          dimnames = list(gene_group$Symbol, tumors))

for(t in tumors) {
  for (g in gene_group$Symbol) { 
    sam <- rownames(pansurv[which(pansurv$type == t),]) 
    expr <- as.numeric(panexpr[g, sam]) 
    
    expr.surv <- data.frame(futime = pansurv[sam, "PFI.time"], 
                            fustat = pansurv[sam, "PFI"],
                            expr = expr)
    
    cox <- coxph(Surv(futime, fustat) ~ expr, data = expr.surv) 
    coxSummary <- summary(cox)
    
    # 提取关键指标
    survland.coxhr[g, t] <- coxSummary$conf.int[1, "exp(coef)"]
    survland.coxp[g, t] <- coxSummary$coefficients[1, "Pr(>|z|)"]
    survland.coxlow[g, t] <- coxSummary$conf.int[1, "lower .95"]
    survland.coxhigh[g, t] <- coxSummary$conf.int[1, "upper .95"]
  }
}

# 转换成长格式数据
create_long_df <- function(hr_mat, p_mat, low_mat, high_mat) {
  df <- hr_mat %>%
    as.data.frame() %>%
    tibble::rownames_to_column("Gene") %>%
    pivot_longer(-Gene, names_to = "Cancer", values_to = "HR") %>%
    left_join(
      p_mat %>%
        as.data.frame() %>%
        tibble::rownames_to_column("Gene") %>%
        pivot_longer(-Gene, names_to = "Cancer", values_to = "pvalue"),
      by = c("Gene", "Cancer")
    ) %>%
    left_join(
      low_mat %>%
        as.data.frame() %>%
        tibble::rownames_to_column("Gene") %>%
        pivot_longer(-Gene, names_to = "Cancer", values_to = "lower"),
      by = c("Gene", "Cancer")
    ) %>%
    left_join(
      high_mat %>%
        as.data.frame() %>%
        tibble::rownames_to_column("Gene") %>%
        pivot_longer(-Gene, names_to = "Cancer", values_to = "upper"),
      by = c("Gene", "Cancer")
    ) %>%
    left_join(gene_group, by = c("Gene" = "Symbol")) %>%
    mutate(
      Significance = case_when(
        pvalue < 0.001 ~ "***",
        pvalue < 0.01 ~ "**",
        pvalue < 0.05 ~ "*",
        TRUE ~ ""
      )
    )
  return(df)
}

plot_df <- create_long_df(survland.coxhr, survland.coxp, survland.coxlow, survland.coxhigh)

# 生成森林图
ggplot(plot_df, aes(x = HR, y = reorder(Cancer, HR), color = Group)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.2, size = 0.8) +
  geom_point(size = 2.5) +
  geom_text(aes(label = Significance), vjust = 0.5, hjust = -0.2, size = 3.5) +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4)) +
  facet_grid(Group ~ ., scales = "free_y", space = "free") +
  coord_cartesian(xlim = c(0.1, 10)) +
  labs(x = "Hazard Ratio (log scale)", y = "Cancer Type", 
       title = "Pan-cancer Survival Analysis") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "top",
    axis.text = element_text(color = "black"),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

# 保存图片
ggsave("survival_forest_plot.pdf", width = 12, height = 8, dpi = 300)