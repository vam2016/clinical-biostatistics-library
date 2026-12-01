## 第 9 章 相关聚类反应的边际模型
## 依赖：geepack、gee、multgee、VGAM、car、sandwich
## 本机 R 4.6.0 实跑。geepack / gee / multgee 为本次从 CRAN 安装。
## 表 9.1、9.2、9.3、9.4 按 PDF 印刷页 253–272 转录；
## 数据文件仅保留讲义需要的列，未改动任何 books/ 下的文件。

## 0. 表 9.1：三种情形下对堕胎合法化的态度
cat("\n================ 0. 表 9.1 堕胎意见 ================\n")
Patterns <- c("111","110","011","010","101","100","001","000")
Male   <- c(342, 26,  6, 21, 11, 32, 19, 356)
Female <- c(440, 25, 14, 18, 14, 47, 22, 457)
A <- rbind(Male, Female); colnames(A) <- Patterns
print(A); cat("合计 =", sum(A), "（男", sum(Male), "，女", sum(Female), "）\n")

## 展开为个体-情形长表
abort <- data.frame()
for (g in 0:1) {
  counts <- if (g == 0) Male else Female
  for (k in 1:8) {
    if (counts[k] == 0) next
    bits <- as.numeric(strsplit(Patterns[k], "")[[1]])
    id0 <- nrow(abort)/3
    for (i in seq_len(counts[k])) {
      person <- id0 + i
      abort <- rbind(abort, data.frame(person = person, gender = g,
                                      situation = 1:3, response = bits))
    }
  }
}
cat("长表行数 =", nrow(abort), "（应为 5550）\n")
abort$sit <- factor(abort$situation, levels = c(3,1,2))

## 1. 把 5550 个观测当独立：ML（= independence GEE 的 naive 结果）
cat("\n================ 1. 忽略聚类的 ML（naive） ================\n")
fit_glm <- glm(response ~ sit + gender, family = binomial, data = abort)
print(summary(fit_glm)$coefficients)

## 2. gee：independence 与 exchangeable 工作相关
cat("\n================ 2. GEE（gee 包） ================\n")
library(gee)
fit_ind <- gee(response ~ sit + gender, id = person, family = binomial,
               corstr = "independence", data = abort)
print(summary(fit_ind)$coefficients)
fit_exch <- gee(response ~ sit + gender, id = person, family = binomial,
                corstr = "exchangeable", data = abort)
print(summary(fit_exch)$coefficients)
cat("exchangeable 工作相关 =", fit_exch$working.correlation[1,2], "\n")

## 3. geepack：稳健 Wald 检验（性别调整后情形效应）
cat("\n================ 3. geepack 的稳健 Wald 检验 ================\n")
library(geepack)
fit_gee <- geeglm(response ~ gender + factor(situation), id = person,
                  family = binomial, corstr = "exchangeable", data = abort)
print(anova(fit_gee))
## 性别 × 情形交互是否显著
fit_int <- geeglm(response ~ gender * factor(situation), id = person,
                  family = binomial, corstr = "exchangeable", data = abort)
cat("交互项 Wald:\n"); print(anova(fit_int))

## 9.3 失眠研究：表 9.2 与表 9.3
cat("\n================ 4. 表 9.2 失眠数据 ================\n")
InsActive <- matrix(c( 7, 4, 1, 0,
                      11, 5, 2, 2,
                      13,23, 3, 1,
                       9,17,13, 8), 4, 4, byrow = TRUE,
                    dimnames = list(c("<20","20-30","30-60",">60"),
                                    c("<20","20-30","30-60",">60")))
InsPlacebo <- matrix(c( 7, 4, 2, 1,
                       14, 5, 1, 0,
                        6, 9,18, 2,
                        4,11,14,22), 4, 4, byrow = TRUE,
                     dimnames = dimnames(InsActive))
cat("Active 合计 =", sum(InsActive), "；Placebo 合计 =", sum(InsPlacebo), "\n")
print(InsActive); print(InsPlacebo)
cat("表 9.3 行边际（初始）：\n")
print(round(rbind(Active = rowSums(InsActive)/sum(InsActive),
                  Placebo = rowSums(InsPlacebo)/sum(InsPlacebo)), 3))
cat("表 9.3 列边际（随访）：\n")
print(round(rbind(Active = colSums(InsActive)/sum(InsActive),
                  Placebo = colSums(InsPlacebo)/sum(InsPlacebo)), 3))

## 展开为个体长表：每个受试者两次有序反应
ins <- data.frame()
case <- 0
for (tr in 0:1) {
  M <- if (tr == 1) InsActive else InsPlacebo
  for (r in 1:4) for (c in 1:4) {
    if (M[r,c] == 0) next
    for (i in seq_len(M[r,c])) {
      case <- case + 1
      ins <- rbind(ins, data.frame(case = case, treat = tr,
                                   occasion = 0:1, response = c(r,c)))
    }
  }
}
cat("受试者数 =", length(unique(ins$case)), "；长表行数 =", nrow(ins), "\n")

## 5. multgee：independence 局部优势比
cat("\n================ 5. 失眠：multgee（LOR = independence） ================\n")
library(multgee)
fit_ins <- ordLORgee(response ~ occasion + treat + occasion:treat,
                     id = case, LORstr = "independence", data = ins)
print(summary(fit_ins))

## 6. 把两次观测当独立：naive 标准误（交互 SE 应为 0.334）
cat("\n================ 6. 失眠：忽略聚类的累积 logit ================\n")
library(VGAM)
fit_ins_naive <- vglm(response ~ occasion + treat + occasion:treat,
                      family = cumulative(parallel = TRUE), data = ins)
print(summary(fit_ins_naive)@coef3)

## 7. 边际均值与差值
cat("\n================ 7. 失眠：边际均值（评分 10,25,45,75） ================\n")
scores <- c(10,25,45,75)
for (tr in 1:0) {
  M <- if (tr == 1) InsActive else InsPlacebo
  init <- sum(rowSums(M)*scores)/sum(M)
  foll <- sum(colSums(M)*scores)/sum(M)
  cat(if (tr == 1) "Active" else "Placebo",
      "：初始 =", round(init,2), "，随访 =", round(foll,2),
      "，差 =", round(init-foll,2), "\n")
}

## 8. 表 9.4：呼吸道疾病与母亲吸烟（12 个二项）
cat("\n================ 8. 表 9.4 呼吸道疾病 ================\n")
Resp <- data.frame(
  no  = c(283, 30,140,21,274,26,134,18,266,32,134,14),
  yes = c( 17, 20, 12,14, 24,26, 14,21, 28,24, 22,17),
  prev= c(  0,  1,  0, 1,  0, 1,  0, 1,  0, 1,  0, 1),
  s   = c(  0,  0,  1, 1,  0, 0,  1, 1,  0, 0,  1, 1),
  t   = c( 10, 10, 10,10,  9, 9,  9, 9,  8, 8,  8, 8)
)
print(Resp)
fit_resp <- glm(cbind(yes,no) ~ prev + s + t, family = binomial, data = Resp)
print(summary(fit_resp)$coefficients)
cat("偏差 =", deviance(fit_resp), " df =", df.residual(fit_resp), "\n")
library(car)
print(Anova(fit_resp))
cat("previous 的乘性效应 exp(2.211) =", exp(coef(fit_resp)["prev"]), "\n")

## 9. 9.4.3：以初始反应为协变量的累积 logit
cat("\n================ 9. 失眠：随访 ~ 治疗 + 初始评分 ================\n")
ins2 <- data.frame()
for (tr in 0:1) {
  M <- if (tr == 1) InsActive else InsPlacebo
  for (r in 1:4) {
    n <- sum(M[r,])
    if (n == 0) next
    ins2 <- rbind(ins2, data.frame(treat = tr, initial = scores[r],
                                   follow1 = M[r,1], follow2 = M[r,2],
                                   follow3 = M[r,3], follow4 = M[r,4],
                                   n = n))
  }
}
print(ins2)
fit_ins2 <- vglm(cbind(follow1,follow2,follow3,follow4) ~ treat + initial,
                 family = cumulative(parallel = TRUE), data = ins2)
print(summary(fit_ins2)@coef3)
cat("治疗效应 exp(0.885) =", exp(coef(fit_ins2)["treat"]), "\n")
