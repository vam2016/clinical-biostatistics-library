## 第 10 章 随机效应：广义线性混合模型
## 依赖：lme4、ordinal、poLCA（本次从 CRAN 安装）、MASS
## 本机 R 4.6.0 实跑。表 10.1、10.2、10.5、10.6、10.7 按 PDF 印刷页 273–298 转录。

## 0. 表 10.1：环境意见（与第 8 章同一张表）
cat("\n================ 0. 表 10.1 配对的 GLMM ================\n")
Env <- matrix(c(227,132,107,678), 2, 2, byrow = TRUE,
              dimnames = list(c("tax_yes","tax_no"), c("cut_yes","cut_no")))
print(Env); cat("合计 =", sum(Env), "\n")
long <- data.frame(person = rep(1:1144, each = 2), question = rep(c(1,0), 1144))
long$y <- c(rep(c(1,1), 227), rep(c(1,0), 132), rep(c(0,1), 107), rep(c(0,0), 678))
library(lme4)
fit_env <- glmer(y ~ question + (1 | person), family = binomial,
                 nAGQ = 50, data = long)
print(summary(fit_env))

## 1. 表 10.2：NBA 罚球（20 位中锋）
cat("\n================ 1. 表 10.2 罚球的小域估计 ================\n")
FreeThrow <- data.frame(
  player = c("Davis","Cousins","Whiteside","Turner","Gasol","Valanciunas","Monroe",
             "Horford","Embiid","Nurkic","Muscala","Gobert","Lopez","Jokic","Dieng",
             "Adams","Kanter","Towns","Vucevic","Drummond"),
  y = c(32, 38, 11, 10, 16, 12, 12, 4, 10, 12, 8, 11, 12, 2, 6, 7, 5, 1, 5, 8),
  T = c(39, 49, 21, 13, 19, 14, 13, 6, 12, 19, 10, 14, 13, 3, 6, 7, 8, 3, 8, 16)
)
FreeThrow$p <- round(FreeThrow$y / FreeThrow$T, 3)
fit_ft <- glmer(cbind(y, T - y) ~ 1 + (1 | player), family = binomial,
                nAGQ = 100, data = FreeThrow)
print(summary(fit_ft))
FreeThrow$pihat <- round(fitted(fit_ft), 3)
print(FreeThrow[order(-FreeThrow$T), ])
cat("总样本比例 =", sum(FreeThrow$y)/sum(FreeThrow$T), "\n")
cat("样本比例的极差 =", range(FreeThrow$p), "；拟合比例的极差 =", range(FreeThrow$pihat), "\n")

## 零方差模型
fit_ft0 <- glm(cbind(y, T - y) ~ 1, family = binomial, data = FreeThrow)
cat("零模型 alpha =", coef(fit_ft0), " 概率 =",
    exp(coef(fit_ft0))/(1+exp(coef(fit_ft0))), "\n")
lr_ft <- deviance(fit_ft0) - as.numeric(-2 * logLik(fit_ft))
cat("LR =", lr_ft, "；未校正右尾 P =", pchisq(lr_ft, 1, lower.tail = FALSE),
    "；边界校正 P =", 0.5*pchisq(lr_ft, 1, lower.tail = FALSE), "\n")
## 表 10.2 的平均绝对距离（用书中印刷的 p、pihat 与赛季末比例）
book_p    <- c(.82,.78,.52,.77,.84,.86,.92,.67,.83,.63,.80,.79,.92,.67,1.00,1.00,.62,.33,.62,.50)
book_pihat<- c(.79,.77,.66,.77,.79,.79,.81,.75,.78,.71,.77,.77,.81,.76,.80,.81,.73,.72,.73,.67)
season    <- c(.80,.77,.63,.81,.84,.81,.74,.80,.78,.57,.77,.65,.81,.82,.81,.61,.79,.83,.67,.39)
cat("样本比例平均绝对距离 =", mean(abs(book_p-season)),
    "；拟合比例平均绝对距离 =", mean(abs(book_pihat-season)), "\n")

## 2. 表 10.3：堕胎意见的 GLMM 与 GEE 对比
cat("\n================ 2. 堕胎意见：GLMM ================\n")
Patterns <- c("111","110","011","010","101","100","001","000")
Male <- c(342,26,6,21,11,32,19,356); Female <- c(440,25,14,18,14,47,22,457)
abort <- data.frame()
for (g in 0:1) { counts <- if (g==0) Male else Female
  for (k in 1:8) { if (counts[k]==0) next
    bits <- as.numeric(strsplit(Patterns[k],"")[[1]])
    for (i in seq_len(counts[k]))
      abort <- rbind(abort, data.frame(person = nrow(abort)/3 + 1, gender = g,
                                       situation = 1:3, response = bits)) } }
abort$sit <- factor(abort$situation, levels = c(3,1,2))
fit_ab <- glmer(response ~ (1 | person) + sit + gender, family = binomial,
                nAGQ = 100, data = abort)
print(summary(fit_ab))
cat("同三种情形全同的个体数 =",
    sum(apply(matrix(abort$response, ncol = 3, byrow = TRUE), 1,
              function(v) length(unique(v)) == 1)), "\n")

## 3. 表 10.4：失眠的累积 logit GLMM（ordinal 包，符号相反）
cat("\n================ 3. 失眠：clmm ================\n")
InsActive <- matrix(c( 7,4,1,0, 11,5,2,2, 13,23,3,1, 9,17,13,8), 4, 4, byrow = TRUE)
InsPlacebo <- matrix(c( 7,4,2,1, 14,5,1,0, 6,9,18,2, 4,11,14,22), 4, 4, byrow = TRUE)
ins <- data.frame(); case <- 0
for (tr in 0:1) { M <- if (tr == 1) InsActive else InsPlacebo
  for (r in 1:4) for (c in 1:4) { if (M[r,c] == 0) next
    for (i in seq_len(M[r,c])) { case <- case + 1
      ins <- rbind(ins, data.frame(case = case, treat = tr,
                                   occasion = 0:1, response = c(r,c))) } } }
ins$resp <- factor(ins$response, ordered = TRUE)
cat("受试者 =", length(unique(ins$case)), "；观测 =", nrow(ins), "\n")
cat("初始-随访相关（评分 10,25,45,75）：")
wide <- reshape(ins, idvar = "case", timevar = "occasion", direction = "wide")
sc <- c(10,25,45,75)
cat(round(cor(sc[wide$response.0], sc[wide$response.1]), 3), "\n")
library(ordinal)
fit_ins <- clmm(resp ~ occasion + treat + occasion:treat + (1 | case),
                nAGQ = 20, data = ins)
print(summary(fit_ins))

## 4. 表 10.5： ulcers 荟萃分析（只用书中 41 项研究的数据结构做演示）
cat("\n================ 4. 溃疡手术的随机截距与随机斜率 ================\n")
## 41 项研究的完整数据本机不可得；这里只复现书中给出的 3 项研究与
## 随机截距模型的“每项研究一个 log OR”结构。为避免伪造，不做 41 项汇总。
Ulcer3 <- data.frame(
  study = c(1,1,5,5,6,6),
  treat = c(1,0,1,0,1,0),
  y = c(7,11,3,0,4,4),
  n = c(15,13,9,12,7,4)
)
print(Ulcer3)
cat("研究 1 的样本 OR =", (7/8)/(11/2),
    "；研究 5 =", (3/6)/(0/12), "（∞）；研究 6 =", (4/3)/(4/0), "（0）\n")
cat("注：41 项研究的完整数据本机不可得，随机截距/斜率的汇总不在此伪造。\n")

## 5. 表 10.6：吸烟预防研究（多水平模型）
cat("\n================ 5. 吸烟预防：两水平模型 ================\n")
## 表 10.6 只给出前两行与最后一行；完整 1600 行数据本机不可得。
## 这里用书中报告的固定效应与随机效应做解释练习，不重新拟合。
cat("书中报告：SC 0.800 (SE 0.169)，TV 0.108 (SE 0.168)，PTHK 0.395 (SE 0.046)\n")
cat("随机效应：班级 sd 0.409，学校 sd 0.253；忽略聚类的 SE：SC 0.106，TV 0.105\n")

## 6. 表 10.7：七位病理医师的潜在类别模型
cat("\n================ 6. 表 10.7 病理医师的潜在类别 ================\n")
Path <- matrix(c(
  0,0,0,0,0,0,0, 34,
  0,0,0,0,1,0,0,  2,
  0,1,0,0,0,0,0,  6,
  0,1,0,0,0,0,1,  1,
  0,1,0,0,1,0,0,  4,
  0,1,0,0,1,0,1,  5,
  1,0,0,0,0,0,0,  2,
  1,0,1,0,1,0,1,  1,
  1,1,0,0,0,0,0,  2,
  1,1,0,0,0,0,1,  1,
  1,1,0,0,1,0,0,  2,
  1,1,0,0,1,0,1,  7,
  1,1,0,0,1,1,1,  1,
  1,1,0,1,0,0,1,  1,
  1,1,0,1,1,0,1,  2,
  1,1,0,1,1,1,1,  3,
  1,1,1,0,1,0,1, 13,
  1,1,1,0,1,1,1,  5,
  1,1,1,1,1,0,1, 10,
  1,1,1,1,1,1,1, 16), 20, 8, byrow = TRUE)
colnames(Path) <- c("A","B","C","D","E","F","G","count")
cat("阳性格数 =", nrow(Path), "；玻片总数 =", sum(Path[,"count"]), "\n")
## 展开成 118 行的个体数据
car <- data.frame()
for (k in 1:nrow(Path)) if (Path[k,"count"] > 0)
  for (i in seq_len(Path[k,"count"]))
    car <- rbind(car, data.frame(A=Path[k,1], B=Path[k,2], C=Path[k,3],
                                 D=Path[k,4], E=Path[k,5], F=Path[k,6], G=Path[k,7]))
cat("个体数据行数 =", nrow(car), "\n")
library(poLCA)
car2 <- 2 - car  # poLCA 要求 1/2
set.seed(1)
for (q in 1:3) {
  f <- poLCA(cbind(A,B,C,D,E,F,G) ~ 1, nclass = q, data = car2, nrep = 5, verbose = FALSE)
  cat("q =", q, "：G2 =", round(f$Gsq, 3), " df =", f$resid.df,
      " AIC =", round(as.numeric(f$aic), 2), "\n")
  if (q == 3) {
    cat("三类别比例：", paste(round(f$P, 3), collapse = ", "), "\n")
    cat("P(Y=1 | class)（列 A–G）：\n")
    for (nm in names(f$probs)) { cat(nm, ":\n"); print(round(f$probs[[nm]], 3)) }
  }
}
