# 脚手架状态

建库日期：2026-10-21。来源：`claude tutorial/missing-data-clinical-trials/`（已完工、构建链验证可用）。

## 已就绪

| 文件 | 来源 | 改动 |
|---|---|---|
| `build.py` | 原样复制 | 无 |
| `templates/chapter.html` | 复制 | 书名、品牌（SD）、页脚引用、`assets/senn.js` |
| `assets/style.css` | 复制 | 全站换色：主色 `#0b5f6b` → `#8a3a2f`（赭石/酒红），明暗两套 |
| `assets/app.js` | 复制 | localStorage 键 `md-*` → `senn-*`，避免与上一本串主题 |
| `assets/katex/` | 原样复制 | 无 |
| `assets/senn.js` | 从 `missing.js` 抽出通用层 | 只保留 1–4 节（分布函数、随机数、线代、Chart），删除全部本书专属估计量；导出名 `window.Senn` |

## 已验证

- `python3 build.py 00` 成功，生成 00-plan.html（29 KB）。
- headless Chrome 检查：KaTeX 错误 0，字面 `**` 0，重复 id 0。
- `node` 冒烟测试 `senn.js`：`qnorm(0.975)=1.95996`、`pnorm(1.96)=0.97500`、`pchisq(3.84,1)=0.94996`，`Chart` 为函数。
- 首页与 00 讲截图检查：主色、明暗切换、侧栏目录正常。

## 已完成（2026-10-21）

| 讲 | 源稿 | HTML | 图 | 练习 | 计算库新增 |
|---|---|---|---|---|---|
| 01 | `src/01-introduction.md` | 67 KB | 1 | 10 | `STAGES`、`DEFAULT_P`、`DEFAULT_DUR`、`cumulativePass`、`geometric`、`sunkTime` |
| 02 | `src/02-history.md` | 107 KB | 1 | 10 | `binom`、`arbuthnott`、`bayes2`、`signTestP` |
| 03 | `src/03-design-interpretation.md` | 139 KB | 2 | 10 | `regressionToMean`、`postStratify` |
| 04 | `src/04-probability-bayes.md` | 109 KB | 1 | 10 | `betacf`、`ibeta`、`qbeta`、`betaBinom`、`pt`、`qt`、`ciCoverage` |
| 05 | `src/05-pharma-statistician.md` | 113 KB | 1 | 10 | `powerTwoSample`、`sampleSizeTwoSample`、`trialTimeline` |
| 06 | `src/06-allocation.md` | 76 KB | 1 | 10 | `splitTable`、`expectedEfficiencyLoss`、`allocationCounts`、`cutOffVariance`、`inferiorAllocations`、`playTheWinnerProportion`、`playTheWinner`、`minimizationScores`、`clusterVariance` |
| 07 | `src/07-baselines.md` | 90 KB | 3 | 10 | `baselineTable`、`binaryCovariateDf`、`estimatorVariance`、`conditionalTypeI`、`tauVariance`、`ancovaPenalty`、`ciSimulation`、`lordParadox`、`lordStratified`、`lateBaseline`、`varianceCurves`、`FIG71`、`fig71Estimates`、`fig71Slide` |
| 08 | `src/08-treatment-effects.md` | 111 KB | 2 | 10 | `dnorm`、`additivityTable`、`logitCurve`、`logitMax`、`logitAt`、`bronchProportion`、`bronchCurve`、`pitmanAre`、`pitmanCurve`、`bpEdge`、`bpResponds`、`bpResponseProb`、`SUMMARY_WEIGHTS`、`optimalCombo`、`nntRisk`、`overlapProb`、`counterfactualTrial`、`responderSplit` |
| 09 | `src/09-subgroups.md` | 109 KB | 4 | 10 | `TABLE91`、`table91Rates`、`simpsonSweep`、`recruitFactor`、`recruitCurve`、`mseCurve`、`optimalWeight`、`optimalCurve`、`subgroupP`、`subgroupPCurve`、`subgroupThreshold`、`qualitativeBound`、`representationTypes` |
| 10 | `src/10-multiplicity.md` | 102 KB | 5 | 10 | `dhyper`、`phyperUpper`、`table103`、`minAttainableP`、`bonferroniPower`、`bonferroniPowerCurve`、`disjunctivePower`、`disjunctiveCurve`、`psiConditional`、`allSignificant`、`conditionalErrorRate`、`conditionalErrorCurve`、`fwerEquicorrelated`、`fwerCompare`、`holmReject`、`bhReject`、`closedTest`、`posteriorMean`、`posteriorVar`、`westfallThreshold` |
| 11 | `src/11-itt-missing.md` | 100 KB | 4 | 10 | `plogis`、`qlogis`、`TABLE111`、`table111Totals`、`pbivnorm`、`tetrachoric`、`table111Stats`、`ittPp`、`ittPpCurve`、`missingMechanism`、`missingMechanismG`、`missingSweep`、`summaryEfficiency`、`summaryCurve`、`locfLinearBias`、`locfExpectedBias`、`appendixVariance`、`mixtureVariance`、`gouldRanks`、`acceptProb`、`qualityRule`、`probabilityRule`、`acceptanceCurves` |
| 12 | `src/12-one-two-sided.md` | 97 KB | 3 | 10 | `table121Prob`、`table121`、`table121OneSided`、`table121Doubled`、`table121AbsDev`、`table121Sweep`、`twoTrialsPower`、`pooledTrialsPower`、`trialsRuleCurves`、`muForPower`、`replicationProbSame`、`replicationBelow`、`replicationIfNull`、`posteriorNullProb`、`posteriorSweep`、`tgn1412Fisher`、`tgn1412Barnard` |
| 13 | `src/13-sample-size.md` | 128 KB | 4 | 10 | `nFormula`、`decisionPrecision`、`applicationAmbiguity`、`nFromFactors`、`powerCurve`、`powerAt`、`conjunctivePerEndpoint`、`conjunctiveInflation`、`likelihoodNormal`、`criticalLikelihoodRatio`、`likelihoodCurves`、`assurance`、`assuranceCurve`、`severity`、`severityCurve`、`severityLimit`、`signMagnitude` |
| 14 | `src/14-multicentre.md` | 82 KB | 2 | 10 | `gammaP`、`pgamma`、`qgamma`、`recruitTime`、`centreWeights`、`typeIIIPenalty`、`typeIIIEfficiencyCurve`、`effectReversalProb`、`effectReversalCurve`、`multicentrePower`、`multicentrePowerCurve`、`logOddsRatio`、`table141Codings` |
| 15 | `src/15-equivalence.md` | 80 KB | 3 | 10 | `tost`、`tostBoundary`、`tostPower`、`riskDiffFromOR`、`orFromRiskDiff`、`maxRiskDiff`、`orForMaxRiskDiff`、`FIG151`、`nEquivalence` |
| 16 | `src/16-meta-analysis.md` | 110 KB | 5 | 10 | `fisherCombine`、`probSuperiority`、`errorDf`、`fixedEffect`、`derSimonianLaird`、`iSquared`、`table161Codings`、`codingSweep`、`twoTrialsRule`、`baselineSlope`、`qualityWeight`、`pairwiseCount` |
| 17 | `src/17-crossover.md` | 62 KB | 3 | 10 | `abbaMeans`、`abbaCells`、`TABLE175`、`TABLE176`、`carryBiasCoefs`、`carryBias`、`STEADY_ALT`、`twoStageError`、`pbivRect`、`carryPower`、`carryN`、`crossoverDf` |
| 18 | `src/18-n-of-1.md` | 52 KB | 3 | 10 | `pvalDensity`、`powerToDelta`、`nof1VarFixed`、`nof1VarRandom`、`nof1ContrastVar`、`shrinkWeight`、`TABLE181`、`nof1LogLik`、`nof1Fit`、`maxMinProb`、`guessProb`、`vasExample`、`expit`、`binomPmf` |
| 19 | `src/19-sequential.md` | 95 KB | 5 | 10 | `gs2`、`gsSim`、`gsCross`、`pocockConstant`、`obfConstant`、`pocockC`、`obfC`、`nominalLevel`、`spendPocock`、`spendOBF`、`inflationAt`、`survivalExample`、`weightedZ`、`bauerKohne`、`truncLik`、`smokingTrial`、`oneSidedPower`、`priorRecovery` |
| 20 | `src/20-dose-finding.md` | 82 KB | 5 | 10 | `designVar`、`pinvSym`、`TABLE201_HALVING`、`TABLE201_TRAD`、`halvingCurrent`、`halvingFinal`、`doseMetameter`、`FIG202`、`fig202Efficacy`、`fig202Harm`、`fig202Net`、`fig202Landmarks`、`CRM_SKELETON`、`CRM_TARGET`、`CRM_START`、`crmPath`、`postMeanTox`、`mcpModContrasts`、`maxTThreshold`、`cholesky` |
| 21 | `src/21-pk-pd.md` | 93 KB | 5 | 10 | `concOral`、`tmaxOral`、`cmaxOral`、`concOralNorm`、`concStacked`、`accumRatio`、`dosesToSteady`、`hillResp`、`c90Ratio`、`dosePropVar`、`twoDoseVar`、`TABLE212`、`tpRatio`、`tpFailProb`、`BQL_BIAS`、`bqlBiasAt`、`SE_RATIO`、`seRatioAt` |
| 22 | `src/22-bioequivalence.md` | 94 KB | 4 | 10 | `BE_DELTA`、`beInLimits`、`beCI90`、`tostP`、`beAcceptProb`、`tostSize`、`tostMaxSE`、`kirkwoodC`、`tostC`、`westlakeC`、`p75ok`、`binomTail`、`f2diss`、`f2FromRMS`、`rmsFromF2`、`switchFailProb` |
| 23 | `src/23-safety.md` | 99 KB | 2 | 10 | `TABLE231`、`kmEstimate`、`kmFromTable`、`kmSteps`、`kmMedian`、`geomPmf`、`expSurv`、`expDens`、`linHazSurv`、`linHazDens`、`linHazMode`、`mixSurv`、`mixHaz`、`ruleOfThree`、`exactUpperZero`、`bayesUpperZero`、`nForUpperLimit`、`disproportionality`、`halfCorrRiskDiff`、`grWeights`、`smr`、`benefitRisk`、`criticalBackground` |
| 24 | `src/24-economics.md` | 125 KB | 5 | 10 | `TABLE241`、`COIN_SEQS`、`coinGame1`、`coinTosses`、`coinGame2`、`coinExpect`、`coinBreakEven`、`pearsonIndex`、`pearsonParallel`、`seqParRatio`、`NET_NODES`、`EDGES_STAR`、`EDGES_CHAIN`、`netVariances`、`netAverage`、`twoVsOne`、`costEffRatio`、`ceAccept`、`ratioSE`、`kwerelPrice`、`kwerelMR`、`kwerelRevAt`、`kwerelMixRev`、`kwerelRev`、`icer`、`nPerArm` |
| 25 | `src/25-pharmacogenetics.md` | 118 KB | 10 | 10 | `hillResp25`、`hwFreq`、`hwSelected`、`TABLE256`、`ssBetweenFromContrasts`、`linWeights`、`linWeightsCurve`、`varMultiplier`、`crossoverResidDf`、`enrichmentScreen`、`benefitNoTest`、`benefitTest`、`benefitGain`、`nntAtTime`、`nntMinTime`、`repeatCrossover`、`tauFromRho` |

二十五讲均通过：KaTeX 错误 0、字面 `**` 0、无重复 id、无断锚点；每个演示都做过隔离截图检查，第 3–25 讲的演示另用 DOM 探针验证控件联动。`code/chapter-01..25.R` 全部实跑，输出原样写进讲义。

第一部分（第 1–5 章）完结；第二部分自第 6 章起，已推进到第 25 章（全书正文完结）。`qt`、`qbeta` 与 R 逐位核对一致（`qt(0.975,24)=2.0639`、`qbeta(0.025,2,2)=0.094299`）。

## 待做（逐讲追加）

- `assets/senn.js` 第 5 节：后续每讲的专属计算，在写该讲时实现并用 `node` 单测。
- `code/chapter-NN.R`：每讲一个，实跑后贴输出。
- `progress.json` 每讲一条 `notes`，记录实跑内容与核对结果。

## 主色占用（避免撞车）

| 书 | 主色 |
|---|---|
| Clinical Trials（Piantadosi） | `#19354b` 深蓝 |
| Handbook of Survival Analysis | `#0f5f5c` 青绿 |
| Estimands in Clinical Trials | `#3b4a8f` 靛蓝 |
| Modelling Survival Data | `#0f5f5c` 青绿（重复） |
| Missing Data | `#0b5f6b` 深青 |
| **本书** | **`#8a3a2f` 赭石/酒红** |
