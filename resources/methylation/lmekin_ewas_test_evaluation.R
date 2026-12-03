arguments <- commandArgs(T)

smoking_ewas <- arguments[1] 
original_ewas <- arguments[2]
random_ewas <- arguments[3]
output_path <- arguments[4]
study_name <- arguments[5]

library(ggplot2)
library(ggpubr)

#glint_ewas <- read.table(
#  glint_ewas,
#  header = TRUE,
#  sep = ",",
#  stringsAsFactors = FALSE
#)
original_ewas_path <- paste0(original_ewas,"_smoking_",study_name,"_unilife.Robj")
load(original_ewas_path) # ewas.out

smoking_ewas_path <- paste0(smoking_ewas,"_smoking_ewas_mcigarette_",study_name,".Rdata")
load(smoking_ewas_path) # results_test
# you may need to change these two lines depending on the format of the original EWAS
original_ewas <- ewas.out$all$table
# this is creating a column of cpg IDs
original_ewas$name <- as.character(rownames(original_ewas))

joint_df <- merge(
  original_ewas,
  results_test,
  by.x="name",by.y = "CpG",
  suffixes = c("_original", "_lmekin")
)

# you may need to change 'coefficient' to the beta/coefficient from the original EWAS
message(paste("correlation between original and lmekin EWAS coefficients for top smoking sites is:",round(cor(joint_df$coefficient, joint_df$beta), 2)))

plot_out <- ggplot() +
  geom_point(data=joint_df, aes(x=coefficient,y=beta), colour="#1F968BFF")+
  labs(title=paste0("Correlation original vs lmekin \n top smoking sites EWAS\ncor=",round(cor(joint_df$coefficient, joint_df$beta), 2)))+
  geom_smooth(method = "lm", se = FALSE)+
  theme_minimal()

jpeg(filename = paste0(output_path,"original_vs_lmekin_top_smoking_correlation_plot.jpg"),width = 8, height = 8, units = "in", res = 600)
print(plot_out)
dev.off()

# test replication
# 1. original EWAS hits
joint_df <- joint_df[order(joint_df$p.value),]
#print(joint_df[1:20,])

joint_df25 <- joint_df[1:25,]
joint_df25[joint_df25$pval_all.y < 0.05/nrow(joint_df25),]
#joint_df25
cor(joint_df25$coefficient, joint_df25$beta)

cor_xy <- cor(joint_df25$coefficient, joint_df25$beta)
#jpeg(filename = paste0(output_path,"effect_plot_meffil_vs_lmekin_top_smoking_ewas.jpg"),width = 8, height = 8, units = "in", res = 600)
coefficient_plot <- plot(joint_df25$coefficient, joint_df25$beta,
     main = paste("meffil vs lmekin top 25 effect sizes,\ncor =",cor_xy),
     xlab = "meffil", ylab = "lmekin", asp=1, 
     #xlim = c(-0.03,0.05), ylim = c(-0.03,0.05), 
     abline(lm(joint_df25$beta ~ joint_df25$coefficient), col="blue"))
#dev.off()

cor_xy <- cor(joint_df25$p.value, joint_df25$p)
#jpeg(filename = paste0(output_path,"pval_plot_meffil_vs_lmekin_top_smoking_ewas.jpg"),width = 8, height = 8, units = "in", res = 600)
p_plot <- plot(joint_df25$p.value, joint_df25$p,
     main = paste("meffil vs lmekin top 25 p values,\ncor =",cor_xy),
     xlab = "meffil", ylab = "lmekin", asp=1, 
     #xlim = c(-0.03,0.05), ylim = c(-0.03,0.05), 
     abline(lm(joint_df25$p ~ joint_df25$p.value), col="blue"))
#dev.off()

cor_xy <- cor(joint_df25$coefficient.se, joint_df25$SE)
#jpeg(filename = paste0(output_path,"SE_plot_meffil_vs_lmekin_top_smoking_ewas.jpg"),width = 8, height = 8, units = "in", res = 600)
se_plot <- plot(joint_df25$coefficient.se, joint_df25$SE,
     main = paste("meffil vs lmekin top 25 standard errors,\ncor =",cor_xy),
     xlab = "meffil", ylab = "lmekin", asp=1, 
     #xlim = c(-0.03,0.05), ylim = c(-0.03,0.05), 
     abline(lm(joint_df25$SE ~ joint_df25$coefficient.se), col="blue"))
#dev.off()

jpeg(filename = paste0(output_path,"_meffil_vs_lmekin_top_smoking_ewas_plots.jpg"),width = 8, height = 8, units = "in", res = 600)
makeplots <- ggarrange(plotlist=c(coefficient_plot,p_plot,se_plot), ncol = 2, nrow = 2)
print(makeplots)
dev.off()


top_range <- c(10,25,50,100,200)
cors_top_range <- function(x){
  all_results_i <- joint_df[1:x,]
  cor_xy <- cor.test(all_results_i$coefficient, all_results_i$beta, alternative = c("two.sided"))
  return(cor_xy)
}

top_cors <- lapply(top_range, FUN = cors_top_range)

message("Top correlations:")
message(top_cors)

# test
test <- joint_df[1:50,]
cor(test$coefficient, test$beta)
test <- joint_df[1:200,]
cor(test$coefficient, test$beta)

cors_binom_test <- function(y){
  all_results_i <- joint_df[1:y,]
  all_results_i <- all_results_i[all_results_i$p.value < 0.05,]
  all_results_i <- all_results_i[sign(all_results_i$coefficient)==sign(all_results_i$beta),]
  binomial.results <- binom.test(x = nrow(all_results_i), n = y, p = 0.05/2, alternative = c("greater"), conf.level = 0.95)
  return(binomial.results)
}
binomial.results.list <- lapply(top_range, FUN = cors_binom_test)
message("Binomial results:")
message(binomial.results.list)



#######################

random_ewas_path <- paste0(random_ewas,"_smoking_ewas_random_",study_name,".Rdata")
load(random_ewas_path) # results_test

# you may need to change these two lines depending on the format of the original EWAS
original_ewas <- ewas.out$all$table
# this is creating a column of cpg IDs
original_ewas$name <- as.character(rownames(original_ewas))

joint_df <- merge(
  original_ewas,
  results_test,
  by.x="name",by.y = "CpG",
  suffixes = c("_original", "_lmekin")
)

# you may need to change 'coefficient' to the beta/coefficient from the original EWAS
message(paste("correlation between original and lmekin EWAS coefficients is:",round(cor(joint_df$coefficient, joint_df$beta), 2)))

plot_out <- ggplot() +
  geom_point(data=joint_df, aes(x=coefficient,y=beta), colour="#1F968BFF")+
  labs(title=paste0("Correlation original vs \nrandom lmekin EWAS\ncor=",round(cor(joint_df$coefficient, joint_df$beta), 2)))+
  geom_smooth(method = "lm", se = FALSE)+
  theme_minimal()

jpeg(filename = paste0(output_path,"original_vs_random_lmekin_correlation_plot.jpg"),width = 8, height = 8, units = "in", res = 600)
print(plot_out)
dev.off()

# test replication
# 1. original EWAS hits
joint_df <- joint_df[order(joint_df$p.value),]
#print(joint_df[1:20,])

joint_df25 <- joint_df[1:25,]
joint_df25[joint_df25$pval_all.y < 0.05/nrow(joint_df25),]
#joint_df25
cor(joint_df25$coefficient, joint_df25$beta)

cor_xy <- cor(joint_df25$coefficient, joint_df25$beta)
#jpeg(filename = paste0(output_path,"effect_plot_meffil_vs_random_lmekin_ewas.jpg"),width = 8, height = 8, units = "in", res = 600)
coefficient_plot <- plot(joint_df25$coefficient, joint_df25$beta,
     main = paste("meffil vs random lmekin top \n25 effect sizes, cor =",cor_xy),
     xlab = "meffil", ylab = "lmekin", asp=1, 
     #xlim = c(-0.03,0.05), ylim = c(-0.03,0.05), 
     abline(lm(joint_df25$beta ~ joint_df25$coefficient), col="blue"))
#dev.off()

cor_xy <- cor(joint_df25$p.value, joint_df25$p)
#jpeg(filename = paste0(output_path,"pval_plot_meffil_vs_random_lmekin_ewas.jpg"),width = 8, height = 8, units = "in", res = 600)
p_plot <- plot(joint_df25$p.value, joint_df25$p,
     main = paste("meffil vs lmekin top 25 p values,\ncor =",cor_xy),
     xlab = "meffil", ylab = "lmekin", asp=1, 
     #xlim = c(-0.03,0.05), ylim = c(-0.03,0.05), 
     abline(lm(joint_df25$p ~ joint_df25$p.value), col="blue"))
#dev.off()

cor_xy <- cor(joint_df25$coefficient.se, joint_df25$SE)
#jpeg(filename = paste0(output_path,"SE_plot_meffil_vs_random_lmekin_ewas.jpg"),width = 8, height = 8, units = "in", res = 600)
se_plot <- plot(joint_df25$coefficient.se, joint_df25$SE,
     main = paste("meffil vs lmekin top 25 standard errors,\ncor =",cor_xy),
     xlab = "meffil", ylab = "lmekin", asp=1, 
     #xlim = c(-0.03,0.05), ylim = c(-0.03,0.05), 
     abline(lm(joint_df25$SE ~ joint_df25$coefficient.se), col="blue"))
#dev.off()



top_range <- c(10,25,50,100,200)
cors_top_range <- function(x){
  all_results_i <- joint_df[1:x,]
  cor_xy <- cor.test(all_results_i$coefficient, all_results_i$beta, alternative = c("two.sided"))
  return(cor_xy)
}

top_cors <- lapply(top_range, FUN = cors_top_range)

message("Top correlations:")
message(top_cors)

# test
test <- joint_df[1:50,]
cor(test$coefficient, test$beta)
test <- joint_df[1:200,]
cor(test$coefficient, test$beta)

cors_binom_test <- function(y){
  all_results_i <- joint_df[1:y,]
  all_results_i <- all_results_i[all_results_i$p.value < 0.05,]
  all_results_i <- all_results_i[sign(all_results_i$coefficient)==sign(all_results_i$beta),]
  binomial.results <- binom.test(x = nrow(all_results_i), n = y, p = 0.05/2, alternative = c("greater"), conf.level = 0.95)
  return(binomial.results)
}
binomial.results.list <- lapply(top_range, FUN = cors_binom_test)
message("Binomial results:")
message(binomial.results.list)



