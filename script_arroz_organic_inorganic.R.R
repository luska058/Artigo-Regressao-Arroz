# ==========================================================
# ARROZ - ORGANIC E INORGANIC
# Regressão múltipla, inferência clássica, Random Forest, XGBoost e SVM
# Variável resposta: SPY
# Autor: Lucas do Nascimento Santos
# ==========================================================

rm(list = ls())
gc()

# ==========================================================
# BLOCO 1 - PACOTES E PLANILHA
# ==========================================================

pacotes <- c(
  "data.table", "dplyr", "tidyr", "readxl", "ggplot2", "skimr",
  "corrplot", "factoextra", "caret", "hydroGOF", "car", "ranger",
  "xgboost", "LiblineaR", "tibble"
)

instalar <- pacotes[!(pacotes %in% installed.packages()[, 1])]
if(length(instalar) > 0) install.packages(instalar)
invisible(lapply(pacotes, library, character.only = TRUE))

arquivo_principal <- file.choose()

if(!tolower(tools::file_ext(arquivo_principal)) %in% c("xlsx", "xls")){
  stop("Selecione uma planilha Excel (.xlsx ou .xls).")
}

abas <- readxl::excel_sheets(arquivo_principal)
abas_norm <- tolower(trimws(abas))

if(!all(c("organic", "inorganic") %in% abas_norm)){
  stop("A planilha precisa conter as abas 'organic' e 'inorganic'.")
}

pasta_banco <- dirname(arquivo_principal)

# ==========================================================
# BLOCO 2 - FUNÇÕES
# ==========================================================

converter_num <- function(x){
  if(is.numeric(x)) return(as.numeric(x))
  as.numeric(gsub(",", ".", trimws(as.character(x)), fixed = TRUE))
}

calc_metrics <- function(obs, pred){
  obs <- as.numeric(obs)
  pred <- as.numeric(pred)

  rmse <- sqrt(mean((obs - pred)^2, na.rm = TRUE))
  mae <- mean(abs(obs - pred), na.rm = TRUE)
  mse <- mean((obs - pred)^2, na.rm = TRUE)
  r2 <- 1 - sum((obs - pred)^2, na.rm = TRUE) /
    sum((obs - mean(obs, na.rm = TRUE))^2, na.rm = TRUE)
  r2_cor <- cor(obs, pred, use = "complete.obs")^2
  mbe <- mean(pred - obs, na.rm = TRUE)
  medae <- median(abs(obs - pred), na.rm = TRUE)
  idx <- which(obs != 0)
  mape <- if(length(idx) > 0){
    mean(abs((obs[idx] - pred[idx]) / obs[idx]), na.rm = TRUE) * 100
  } else {
    NA_real_
  }
  nse <- hydroGOF::NSE(sim = pred, obs = obs)
  d_ind <- hydroGOF::d(sim = pred, obs = obs)
  skill <- 1 - sqrt((1 - r2_cor)^2 + (1 - d_ind)^2)

  data.frame(
    RMSE = rmse,
    MAE = mae,
    MSE = mse,
    MAPE = mape,
    R2 = r2,
    R2_Cor = r2_cor,
    MBE = mbe,
    MedAE = medae,
    NSE = nse,
    Willmott_d = d_ind,
    Skill = skill
  )
}

calcular_vif <- function(dados, variaveis){
  modelo <- lm(reformulate(variaveis, response = "SPY"), data = dados)
  valores <- car::vif(modelo)

  data.frame(
    Variavel = names(valores),
    VIF = as.numeric(valores),
    row.names = NULL
  ) |>
    dplyr::arrange(dplyr::desc(VIF))
}

plot_obs_pred <- function(obs, pred, titulo, arquivo){
  p <- ggplot2::ggplot(
    data.frame(Observado = obs, Predito = pred),
    ggplot2::aes(x = Observado, y = Predito)
  ) +
    ggplot2::geom_point(alpha = 0.60) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2) +
    ggplot2::theme_bw(base_size = 14) +
    ggplot2::labs(
      title = paste(titulo, "- observado vs. predito"),
      x = "SPY observado",
      y = "SPY predito"
    )

  ggplot2::ggsave(arquivo, p, width = 7, height = 6, dpi = 300)
}


# ----------------------------------------------------------
# Formatação de p-valor para tabelas e relatórios
# ----------------------------------------------------------
formatar_p <- function(p){
  ifelse(
    is.na(p),
    NA_character_,
    ifelse(
      p < 0.001,
      "<0,001",
      sub("\\.", ",", formatC(p, format = "f", digits = 4))
    )
  )
}

# ----------------------------------------------------------
# Inferência clássica e diagnósticos da regressão múltipla
# ----------------------------------------------------------
inferencia_classica_lm <- function(modelo_lm, sistema){

  resumo_lm <- summary(modelo_lm)

  n <- nobs(modelo_lm)
  R2 <- resumo_lm$r.squared
  R2_ajustado <- resumo_lm$adj.r.squared
  erro_padrao_residual <- resumo_lm$sigma

  # ========================================================
  # ANOVA CLÁSSICA: REGRESSÃO / RESÍDUO / TOTAL
  # ========================================================

  y <- model.response(model.frame(modelo_lm))

  SQ_total <- sum((y - mean(y))^2)
  SQ_erro <- sum(residuals(modelo_lm)^2)
  SQ_reg <- SQ_total - SQ_erro

  GL_total <- length(y) - 1
  GL_erro <- df.residual(modelo_lm)
  GL_reg <- GL_total - GL_erro

  QM_reg <- SQ_reg / GL_reg
  QM_erro <- SQ_erro / GL_erro

  F_calc <- QM_reg / QM_erro
  p_global <- pf(
    F_calc,
    df1 = GL_reg,
    df2 = GL_erro,
    lower.tail = FALSE
  )

  anova_classica <- data.frame(
    Fonte = c("Regressao", "Residuo", "Total"),
    GL = c(GL_reg, GL_erro, GL_total),
    SQ = c(SQ_reg, SQ_erro, SQ_total),
    QM = c(QM_reg, QM_erro, NA_real_),
    F = c(F_calc, NA_real_, NA_real_),
    p_valor = c(p_global, NA_real_, NA_real_),
    p_texto = c(formatar_p(p_global), NA_character_, NA_character_)
  )

  write.csv(
    anova_classica,
    "Models/LM_ANOVA_Classica.csv",
    row.names = FALSE
  )

  capture.output(
    {
      cat("ANOVA CLÁSSICA DA REGRESSÃO LINEAR MÚLTIPLA\n")
      cat("Sistema:", sistema, "\n\n")
      print(anova_classica)
      cat("\nDecomposição: SQT = SQR + SQE\n")
      cat("SQT =", round(SQ_total, 4),
          "; SQR =", round(SQ_reg, 4),
          "; SQE =", round(SQ_erro, 4), "\n")
      cat("\nF(", GL_reg, ", ", GL_erro, ") = ",
          round(F_calc, 4), sep = "")
      cat("\np-valor = ", formatar_p(p_global), "\n", sep = "")
    },
    file = "Models/LM_ANOVA_Classica.txt"
  )

  # ========================================================
  # RESUMO DO AJUSTE
  # ========================================================

  resumo_ajuste <- data.frame(
    Sistema = sistema,
    N = n,
    R2 = R2,
    R2_Ajustado = R2_ajustado,
    Erro_Padrao_Residual = erro_padrao_residual,
    GL_Regressao = GL_reg,
    GL_Residuo = GL_erro,
    F_Global = F_calc,
    p_Global = p_global,
    p_Global_Texto = formatar_p(p_global)
  )

  write.csv(
    resumo_ajuste,
    "Models/LM_Resumo_Ajuste.csv",
    row.names = FALSE
  )

  # ========================================================
  # COEFICIENTES E TESTES t INDIVIDUAIS
  # ========================================================

  coeficientes <- as.data.frame(coef(resumo_lm))
  coeficientes$Variavel <- rownames(coeficientes)
  rownames(coeficientes) <- NULL

  # Intervalos de confiança de 95% usando a distribuição t
  t_critico_95 <- qt(0.975, df = GL_erro)

  coeficientes <- coeficientes |>
    dplyr::select(
      Variavel,
      Estimate,
      `Std. Error`,
      `t value`,
      `Pr(>|t|)`
    ) |>
    dplyr::rename(
      Estimativa = Estimate,
      Erro_Padrao = `Std. Error`,
      t = `t value`,
      p_valor = `Pr(>|t|)`
    ) |>
    dplyr::mutate(
      IC95_Inferior = Estimativa - t_critico_95 * Erro_Padrao,
      IC95_Superior = Estimativa + t_critico_95 * Erro_Padrao,
      p_texto = formatar_p(p_valor),
      Significativo_5pct = p_valor < 0.05
    )

  write.csv(
    coeficientes,
    "Models/LM_Coefficients.csv",
    row.names = FALSE
  )

  # Tabela específica para inferência dos coeficientes com IC de 95%
  write.csv(
    coeficientes |>
      dplyr::select(
        Variavel, Estimativa, Erro_Padrao, t, p_valor, p_texto,
        IC95_Inferior, IC95_Superior, Significativo_5pct
      ),
    "Models/LM_Coeficientes_IC95.csv",
    row.names = FALSE
  )

  coeficientes_significativos <- coeficientes |>
    dplyr::filter(
      Variavel != "(Intercept)",
      p_valor < 0.05
    )

  write.csv(
    coeficientes_significativos,
    "Models/LM_Coeficientes_Significativos.csv",
    row.names = FALSE
  )

  variaveis_agronomicas <- c(
    "DFF", "PH", "FLL", "FLB", "PL", "NTPP",
    "NPTP", "HSW", "NFGPP", "KL", "KB", "SF"
  )

  coef_agronomicos <- coeficientes |>
    dplyr::filter(Variavel %in% variaveis_agronomicas)

  agronomicos_significativos <- coef_agronomicos |>
    dplyr::filter(p_valor < 0.05)

  write.csv(
    coef_agronomicos,
    "Models/LM_Coeficientes_Agronomicos.csv",
    row.names = FALSE
  )

  write.csv(
    agronomicos_significativos,
    "Models/LM_Coeficientes_Agronomicos_Significativos.csv",
    row.names = FALSE
  )

  # ========================================================
  # ANÁLISE DE RESÍDUOS
  # ========================================================

  # Normalidade dos resíduos: teste de Shapiro-Wilk
  teste_shapiro <- shapiro.test(residuals(modelo_lm))

  diagnosticos <- data.frame(
    Teste = "Shapiro-Wilk",
    Estatistica = as.numeric(teste_shapiro$statistic),
    p_valor = teste_shapiro$p.value,
    p_texto = formatar_p(teste_shapiro$p.value)
  )

  write.csv(
    diagnosticos,
    "Models/LM_Diagnosticos_Testes.csv",
    row.names = FALSE
  )

  capture.output(
    {
      cat("ANÁLISE DE RESÍDUOS DA REGRESSÃO LINEAR MÚLTIPLA\n")
      cat("Sistema:", sistema, "\n\n")
      cat("===== SHAPIRO-WILK =====\n")
      print(teste_shapiro)
      cat("\nInterpretação: p < 0,05 indica evidência contra a normalidade dos resíduos.\n")
    },
    file = "Models/LM_Diagnosticos_Testes.txt"
  )

  # ========================================================
  # POSSÍVEIS OBSERVAÇÕES DISCREPANTES (OUTLIERS)
  # ========================================================

  # Critério de triagem: |resíduo studentizado| > 2.
  # A classificação é apenas indicativa e não implica remoção automática.
  residuos_diagnostico <- data.frame(
    Observacao = seq_len(nobs(modelo_lm)),
    Residuo = residuals(modelo_lm),
    Residuo_Studentizado = rstudent(modelo_lm)
  ) |>
    dplyr::mutate(
      Abs_Residuo_Studentizado = abs(Residuo_Studentizado),
      Possivel_Outlier = Abs_Residuo_Studentizado > 2
    ) |>
    dplyr::arrange(dplyr::desc(Abs_Residuo_Studentizado))

  possiveis_outliers <- residuos_diagnostico |>
    dplyr::filter(Possivel_Outlier)

  write.csv(
    residuos_diagnostico,
    "Models/LM_Analise_Residuos_Outliers.csv",
    row.names = FALSE
  )

  write.csv(
    possiveis_outliers,
    "Models/LM_Possiveis_Outliers.csv",
    row.names = FALSE
  )

  # Remover arquivo legado para evitar confusão com versões anteriores
  if(file.exists("Models/LM_Observacoes_Influentes.csv")){
    file.remove("Models/LM_Observacoes_Influentes.csv")
  }

  # ========================================================
  # MOSTRAR RESUMO NO CONSOLE
  # ========================================================

  cat("\n==========================================================\n")
  cat("INFERÊNCIA CLÁSSICA -", toupper(sistema), "\n")
  cat("==========================================================\n")
  cat("N =", n, "\n")
  cat("R² =", round(R2, 4), "\n")
  cat("R² ajustado =", round(R2_ajustado, 4), "\n")
  cat("Erro-padrão residual =", round(erro_padrao_residual, 4), "\n")
  cat("F(", GL_reg, ", ", GL_erro, ") = ", round(F_calc, 4), sep = "")
  cat("\np-valor =", formatar_p(p_global), "\n")

  cat("\nVariáveis agronômicas significativas a 5% (com IC95%):\n")
  if(nrow(agronomicos_significativos) == 0){
    cat("Nenhuma.\n")
  } else {
    print(agronomicos_significativos)
  }

  cat("\nShapiro-Wilk dos resíduos: W =",
      round(as.numeric(teste_shapiro$statistic), 4),
      "; p =", formatar_p(teste_shapiro$p.value), "\n")

  cat("Possíveis outliers pelo critério |resíduo studentizado| > 2:",
      nrow(possiveis_outliers), "\n")

  if(nrow(possiveis_outliers) > 0){
    print(possiveis_outliers)
  }

  invisible(
    list(
      resumo = resumo_ajuste,
      anova = anova_classica,
      coeficientes = coeficientes,
      agronomicos = coef_agronomicos,
      agronomicos_significativos = agronomicos_significativos,
      diagnosticos = diagnosticos,
      residuos_diagnostico = residuos_diagnostico,
      possiveis_outliers = possiveis_outliers
    )
  )
}

# ==========================================================
# BLOCO 3 - ANÁLISE DE CADA SISTEMA
# ==========================================================

analisar_sistema <- function(sistema){

  aba <- abas[match(sistema, abas_norm)]
  pasta_saida <- file.path(pasta_banco, paste0("Analise_", sistema))

  dir.create(pasta_saida, showWarnings = FALSE, recursive = TRUE)
  diretorio_anterior <- getwd()
  on.exit(setwd(diretorio_anterior), add = TRUE)
  setwd(pasta_saida)

  pastas <- c(
    "Resultados", "Figures", "Tables", "Models", "Objetos",
    "Figures/Statistical_Models", "Figures/MachineLearning"
  )

  invisible(lapply(
    pastas,
    dir.create,
    showWarnings = FALSE,
    recursive = TRUE
  ))

  # ========================================================
  # IMPORTAÇÃO E ORGANIZAÇÃO
  # ========================================================

  dados <- readxl::read_excel(arquivo_principal, sheet = aba) |>
    as.data.frame()

  names(dados) <- trimws(names(dados))
  dados <- dados[, colSums(!is.na(dados)) > 0, drop = FALSE]

  colunas <- c(
    "Year", "Genotype", "Rep", "DFF", "PH", "FLL", "FLB", "LA",
    "PL", "NTPP", "NPTP", "SPY", "HSW", "NGPP", "NFGPP", "KL",
    "KB", "SF"
  )

  faltantes <- setdiff(colunas, names(dados))

  if(length(faltantes) > 0){
    stop(
      paste(
        "Colunas ausentes na aba",
        sistema,
        ":",
        paste(faltantes, collapse = ", ")
      )
    )
  }

  dados <- dados |>
    dplyr::select(dplyr::all_of(colunas))

  numericas <- c(
    "DFF", "PH", "FLL", "FLB", "LA", "PL", "NTPP", "NPTP",
    "SPY", "HSW", "NGPP", "NFGPP", "KL", "KB", "SF"
  )

  dados[numericas] <- lapply(dados[numericas], converter_num)

  dados <- dados |>
    dplyr::mutate(
      Year = factor(Year),
      Genotype = factor(Genotype),
      Rep = factor(Rep)
    ) |>
    dplyr::distinct()

  duplicados <- dados |>
    dplyr::count(Year, Genotype, Rep) |>
    dplyr::filter(n > 1)

  na_table <- data.frame(
    Variavel = names(dados),
    NA_Total = colSums(is.na(dados))
  ) |>
    dplyr::arrange(dplyr::desc(NA_Total))

  desc_spy <- dados |>
    dplyr::summarise(
      n = sum(!is.na(SPY)),
      media = mean(SPY, na.rm = TRUE),
      mediana = median(SPY, na.rm = TRUE),
      desvio_padrao = sd(SPY, na.rm = TRUE),
      minimo = min(SPY, na.rm = TRUE),
      maximo = max(SPY, na.rm = TRUE)
    )

  data.table::fwrite(
    dados,
    "Resultados/02_base_modelagem_arroz.csv",
    bom = TRUE
  )

  write.csv(
    na_table,
    "Resultados/01_missing_values.csv",
    row.names = FALSE
  )

  write.csv(
    desc_spy,
    "Resultados/03_descritivas_SPY.csv",
    row.names = FALSE
  )

  write.csv(
    duplicados,
    "Resultados/04_duplicacoes_Year_Genotype_Rep.csv",
    row.names = FALSE
  )

  print(desc_spy)

  # ========================================================
  # EDA, ANOVAS EXPLORATÓRIAS, PCA E VIF
  # ========================================================

  p1 <- ggplot2::ggplot(dados, ggplot2::aes(x = SPY)) +
    ggplot2::geom_histogram(bins = 30, fill = "steelblue", color = "black") +
    ggplot2::theme_bw(base_size = 14) +
    ggplot2::labs(
      x = "Produção por planta (SPY)",
      y = "Frequência",
      title = paste("Distribuição de SPY -", sistema)
    )

  ggplot2::ggsave(
    "Figures/Figure1_Histograma_SPY.png",
    p1,
    width = 8,
    height = 6,
    dpi = 300
  )

  p2 <- ggplot2::ggplot(
    dados,
    ggplot2::aes(x = Year, y = SPY, fill = Year)
  ) +
    ggplot2::geom_boxplot() +
    ggplot2::theme_bw(base_size = 14) +
    ggplot2::theme(legend.position = "none") +
    ggplot2::labs(
      x = "Ano",
      y = "SPY",
      title = paste("SPY por ano -", sistema)
    )

  ggplot2::ggsave(
    "Figures/Figure2_SPY_Year.png",
    p2,
    width = 8,
    height = 6,
    dpi = 300
  )

  p3 <- ggplot2::ggplot(
    dados,
    ggplot2::aes(x = Genotype, y = SPY, fill = Genotype)
  ) +
    ggplot2::geom_boxplot() +
    ggplot2::theme_bw(base_size = 13) +
    ggplot2::theme(
      legend.position = "none",
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1)
    ) +
    ggplot2::labs(
      x = "Genótipo",
      y = "SPY",
      title = paste("SPY por genótipo -", sistema)
    )

  ggplot2::ggsave(
    "Figures/Figure3_SPY_Genotype.png",
    p3,
    width = 12,
    height = 7,
    dpi = 300
  )

  p4 <- ggplot2::ggplot(
    dados,
    ggplot2::aes(x = Rep, y = SPY, fill = Rep)
  ) +
    ggplot2::geom_boxplot() +
    ggplot2::theme_bw(base_size = 14) +
    ggplot2::theme(legend.position = "none") +
    ggplot2::labs(
      x = "Repetição",
      y = "SPY",
      title = paste("SPY por repetição -", sistema)
    )

  ggplot2::ggsave(
    "Figures/Figure4_SPY_Rep.png",
    p4,
    width = 8,
    height = 6,
    dpi = 300
  )

  media_genotipo <- dados |>
    dplyr::group_by(Genotype) |>
    dplyr::summarise(
      SPY_medio = mean(SPY, na.rm = TRUE),
      .groups = "drop"
    )

  p5 <- ggplot2::ggplot(
    media_genotipo,
    ggplot2::aes(x = reorder(Genotype, SPY_medio), y = SPY_medio)
  ) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::theme_bw(base_size = 13) +
    ggplot2::labs(
      x = "Genótipo",
      y = "SPY médio",
      title = paste("Média de SPY por genótipo -", sistema)
    )

  ggplot2::ggsave(
    "Figures/Figure5_Media_SPY_Genotype.png",
    p5,
    width = 9,
    height = 8,
    dpi = 300
  )

  cor_mat <- cor(
    dados |>
      dplyr::select(dplyr::all_of(numericas)),
    use = "pairwise.complete.obs"
  )

  png(
    "Figures/Figure6_Correlation_Heatmap.png",
    width = 2800,
    height = 2500,
    res = 300
  )

  corrplot::corrplot(
    cor_mat,
    method = "color",
    type = "upper",
    tl.cex = 0.65,
    number.cex = 0.55,
    addCoef.col = "black"
  )

  dev.off()

  write.csv(
    cor_mat,
    "Tables/Table_Correlation_Matrix.csv",
    row.names = TRUE
  )

  dados_pca <- dados |>
    dplyr::select(dplyr::all_of(numericas)) |>
    tidyr::drop_na()

  dados_pca <- dados_pca[
    ,
    sapply(dados_pca, var) > 0,
    drop = FALSE
  ]

  pca <- prcomp(dados_pca, center = TRUE, scale. = TRUE)

  png(
    "Figures/Figure7_PCA_Biplot.png",
    width = 2600,
    height = 2300,
    res = 300
  )

  print(factoextra::fviz_pca_biplot(pca, repel = TRUE))
  dev.off()

  capture.output(
    summary(pca),
    file = "Tables/PCA_Summary.txt"
  )

  cluster_genotipo <- dados |>
    dplyr::group_by(Genotype) |>
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(numericas),
        ~ mean(.x, na.rm = TRUE)
      ),
      .groups = "drop"
    )

  cluster_mat <- cluster_genotipo |>
    dplyr::select(-Genotype)

  cluster_mat <- scale(
    cluster_mat[
      ,
      sapply(cluster_mat, var) > 0,
      drop = FALSE
    ]
  )

  rownames(cluster_mat) <- cluster_genotipo$Genotype

  hc <- hclust(dist(cluster_mat), method = "ward.D2")

  png(
    "Figures/Figure8_Dendrograma_Genotipos.png",
    width = 2800,
    height = 2400,
    res = 300
  )

  plot(
    hc,
    main = paste("Agrupamento dos genótipos -", sistema),
    xlab = "",
    sub = ""
  )

  dev.off()

  tabela_genotipo <- dados |>
    dplyr::group_by(Genotype) |>
    dplyr::summarise(
      n = sum(!is.na(SPY)),
      SPY_medio = mean(SPY, na.rm = TRUE),
      SPY_dp = sd(SPY, na.rm = TRUE),
      SPY_min = min(SPY, na.rm = TRUE),
      SPY_max = max(SPY, na.rm = TRUE),
      .groups = "drop"
    )

  write.csv(
    tabela_genotipo,
    "Tables/Table1_Descriptive_By_Genotype.csv",
    row.names = FALSE
  )

  anova_ano <- aov(SPY ~ Year, data = dados)
  anova_genotipo <- aov(SPY ~ Genotype, data = dados)
  anova_rep <- aov(SPY ~ Rep, data = dados)

  capture.output(
    summary(anova_ano),
    file = "Tables/ANOVA_Year.txt"
  )

  capture.output(
    summary(anova_genotipo),
    file = "Tables/ANOVA_Genotype.txt"
  )

  capture.output(
    summary(anova_rep),
    file = "Tables/ANOVA_Rep.txt"
  )

  vif_antes <- calcular_vif(
    dados,
    c(
      "DFF", "PH", "FLL", "FLB", "LA", "PL", "NTPP",
      "NPTP", "HSW", "NGPP", "NFGPP", "KL", "KB", "SF"
    )
  )

  vif_depois <- calcular_vif(
    dados,
    c(
      "DFF", "PH", "FLL", "FLB", "PL", "NTPP",
      "NPTP", "HSW", "NFGPP", "KL", "KB", "SF"
    )
  )

  write.csv(
    vif_antes,
    "Tables/VIF_Antes_Retirada_LA_NGPP.csv",
    row.names = FALSE
  )

  write.csv(
    vif_depois,
    "Tables/VIF_Depois_Retirada_LA_NGPP.csv",
    row.names = FALSE
  )

  # ========================================================
  # PREPARAÇÃO PARA MODELAGEM
  # ========================================================

  preditores <- c(
    "Year", "Genotype", "Rep", "DFF", "PH", "FLL", "FLB",
    "PL", "NTPP", "NPTP", "HSW", "NFGPP", "KL", "KB", "SF"
  )

  dados_modelo <- dados |>
    dplyr::select(SPY, dplyr::all_of(preditores)) |>
    tidyr::drop_na()

  # ========================================================
  # DIVISÃO TREINO / TESTE
  # ========================================================

  set.seed(1234)

  train_index <- caret::createDataPartition(
    dados_modelo$Genotype,
    p = 0.80,
    list = FALSE
  )

  train <- dados_modelo[train_index, , drop = FALSE]
  test <- dados_modelo[-train_index, , drop = FALSE]

  train_x_raw <- train |>
    dplyr::select(dplyr::all_of(preditores))

  test_x_raw <- test |>
    dplyr::select(dplyr::all_of(preditores))

  dummy <- caret::dummyVars(
    ~ .,
    data = train_x_raw,
    fullRank = TRUE
  )

  x_train <- predict(dummy, train_x_raw) |>
    as.data.frame()

  x_test <- predict(dummy, test_x_raw) |>
    as.data.frame()

  # Remover somente colunas com variância exatamente zero
  variancia_zero <- vapply(
    x_train,
    function(x){
      v <- var(x, na.rm = TRUE)
      is.na(v) || v == 0
    },
    logical(1)
  )

  if(any(variancia_zero)){
    x_train <- x_train[, !variancia_zero, drop = FALSE]
    x_test <- x_test[, !variancia_zero, drop = FALSE]
  }

  y_train <- train$SPY
  y_test <- test$SPY

  # ========================================================
  # MESMOS FOLDS PARA RF, XGBOOST E SVM
  # 10 folds x 3 repetições
  # ========================================================

  set.seed(2026)

  folds_treino <- caret::createMultiFolds(
    y_train,
    k = 10,
    times = 3
  )

  folds_validacao <- lapply(
    folds_treino,
    function(idx_treino){
      setdiff(seq_len(nrow(train)), idx_treino)
    }
  )

  ctrl <- caret::trainControl(
    method = "repeatedcv",
    number = 10,
    repeats = 3,
    index = folds_treino,
    indexOut = folds_validacao,
    savePredictions = "final",
    verboseIter = TRUE,
    allowParallel = FALSE
  )

  # ========================================================
  # REGRESSÃO LINEAR MÚLTIPLA
  # ========================================================

  modelo_lm <- lm(
    SPY ~
      Year + Genotype + Rep +
      DFF + PH + FLL + FLB + PL +
      NTPP + NPTP + HSW + NFGPP +
      KL + KB + SF,
    data = train
  )

  capture.output(
    summary(modelo_lm),
    file = "Models/LM_Summary.txt"
  )

  # Inferência clássica: ANOVA global, testes t e diagnósticos
  inferencia_lm <- inferencia_classica_lm(
    modelo_lm = modelo_lm,
    sistema = sistema
  )

  pred_lm <- predict(modelo_lm, newdata = test)
  met_lm <- calc_metrics(y_test, pred_lm)
  met_lm$Modelo <- "Regressao_Linear_Multipla"

  saveRDS(
    modelo_lm,
    "Models/modelo_lm.rds"
  )

  png(
    "Figures/Statistical_Models/LM_Diagnostics.png",
    width = 2400,
    height = 1800,
    res = 300
  )

  par(mfrow = c(2, 2))
  plot(modelo_lm)
  dev.off()

  plot_obs_pred(
    y_test,
    pred_lm,
    "Regressao_Linear_Multipla",
    "Figures/Statistical_Models/LM_ObsPred.png"
  )

  # ========================================================
  # RANDOM FOREST
  # ========================================================

  set.seed(123)
  p <- ncol(x_train)

  grid_rf <- expand.grid(
    mtry = unique(
      c(
        max(2, round(sqrt(p))),
        max(2, round(p / 3))
      )
    ),
    splitrule = "variance",
    min.node.size = c(3, 5, 10)
  )

  modelo_rf <- caret::train(
    x = x_train,
    y = y_train,
    method = "ranger",
    trControl = ctrl,
    tuneGrid = grid_rf,
    metric = "RMSE",
    num.trees = 500,
    importance = "impurity",
    num.threads = 3
  )

  pred_rf <- predict(modelo_rf, newdata = x_test)
  met_rf <- calc_metrics(y_test, pred_rf)
  met_rf$Modelo <- "Random_Forest"

  saveRDS(
    modelo_rf,
    "Models/modelo_rf.rds"
  )

  imp_rf <- caret::varImp(
    modelo_rf,
    scale = FALSE
  )$importance |>
    tibble::rownames_to_column("Variavel") |>
    dplyr::arrange(dplyr::desc(Overall))

  write.csv(
    imp_rf,
    "Models/RF_Importance.csv",
    row.names = FALSE
  )

  p_rf <- imp_rf |>
    dplyr::slice_head(n = min(20, nrow(imp_rf))) |>
    ggplot2::ggplot(
      ggplot2::aes(
        x = reorder(Variavel, Overall),
        y = Overall
      )
    ) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::theme_bw(base_size = 13) +
    ggplot2::labs(
      x = "",
      y = "Importância",
      title = paste("Importância - Random Forest -", sistema)
    )

  ggplot2::ggsave(
    "Figures/MachineLearning/RF_Importance.png",
    p_rf,
    width = 8,
    height = 7,
    dpi = 300
  )

  # ========================================================
  # XGBOOST
  # ========================================================

  x_train_mat <- as.matrix(x_train)
  x_test_mat <- as.matrix(x_test)
  storage.mode(x_train_mat) <- "double"
  storage.mode(x_test_mat) <- "double"

  grid_xgb <- data.frame(
    Configuracao = 1:2,
    nrounds = c(300, 300),
    max_depth = c(4, 6),
    eta = c(0.05, 0.05),
    gamma = c(0, 0),
    colsample_bytree = c(0.8, 0.8),
    min_child_weight = c(3, 3),
    subsample = c(0.8, 0.8)
  )

  # Usar exatamente os mesmos folds definidos para todos os modelos
  folds_xgb <- folds_validacao

  resultados_cv_xgb <- data.frame()

  for(i in seq_len(nrow(grid_xgb))){
    for(j in seq_along(folds_xgb)){
      idx_val <- folds_xgb[[j]]
      idx_treino <- setdiff(seq_len(nrow(x_train_mat)), idx_val)

      dtr <- xgboost::xgb.DMatrix(
        data = x_train_mat[idx_treino, , drop = FALSE],
        label = y_train[idx_treino]
      )

      dva <- xgboost::xgb.DMatrix(
        data = x_train_mat[idx_val, , drop = FALSE],
        label = y_train[idx_val]
      )

      params <- list(
        objective = "reg:squarederror",
        eval_metric = "rmse",
        eta = grid_xgb$eta[i],
        max_depth = grid_xgb$max_depth[i],
        gamma = grid_xgb$gamma[i],
        colsample_bytree = grid_xgb$colsample_bytree[i],
        min_child_weight = grid_xgb$min_child_weight[i],
        subsample = grid_xgb$subsample[i],
        nthread = 3
      )

      set.seed(1000 + i * 100 + j)

      mod <- xgboost::xgb.train(
        params = params,
        data = dtr,
        nrounds = grid_xgb$nrounds[i],
        verbose = 0
      )

      pr <- predict(mod, dva)

      resultados_cv_xgb <- rbind(
        resultados_cv_xgb,
        data.frame(
          Configuracao = i,
          Fold = names(folds_xgb)[j],
          RMSE = sqrt(mean((y_train[idx_val] - pr)^2))
        )
      )
    }
  }

  resumo_xgb <- resultados_cv_xgb |>
    dplyr::group_by(Configuracao) |>
    dplyr::summarise(
      RMSE_Medio = mean(RMSE),
      RMSE_DP = sd(RMSE),
      .groups = "drop"
    ) |>
    dplyr::arrange(RMSE_Medio)

  write.csv(
    resultados_cv_xgb,
    "Models/XGB_CrossValidation_Detailed.csv",
    row.names = FALSE
  )

  write.csv(
    resumo_xgb,
    "Models/XGB_CrossValidation_Summary.csv",
    row.names = FALSE
  )

  melhor_xgb <- resumo_xgb$Configuracao[1]
  par_xgb <- grid_xgb[melhor_xgb, , drop = FALSE]

  dtrain <- xgboost::xgb.DMatrix(
    data = x_train_mat,
    label = y_train
  )

  dtest <- xgboost::xgb.DMatrix(
    data = x_test_mat,
    label = y_test
  )

  params_final <- list(
    objective = "reg:squarederror",
    eval_metric = "rmse",
    eta = par_xgb$eta,
    max_depth = par_xgb$max_depth,
    gamma = par_xgb$gamma,
    colsample_bytree = par_xgb$colsample_bytree,
    min_child_weight = par_xgb$min_child_weight,
    subsample = par_xgb$subsample,
    nthread = 3
  )

  set.seed(123)

  modelo_xgb <- xgboost::xgb.train(
    params = params_final,
    data = dtrain,
    nrounds = par_xgb$nrounds,
    verbose = 0
  )

  pred_xgb <- predict(modelo_xgb, dtest)
  met_xgb <- calc_metrics(y_test, pred_xgb)
  met_xgb$Modelo <- "XGBoost"

  saveRDS(
    modelo_xgb,
    "Models/modelo_xgb.rds"
  )

  xgboost::xgb.save(
    modelo_xgb,
    "Models/modelo_xgb.json"
  )

  imp_xgb <- xgboost::xgb.importance(
    feature_names = colnames(x_train_mat),
    model = modelo_xgb
  )

  write.csv(
    imp_xgb,
    "Models/XGB_Importance.csv",
    row.names = FALSE
  )

  png(
    "Figures/MachineLearning/XGB_Importance.png",
    width = 2500,
    height = 2200,
    res = 300
  )

  xgboost::xgb.plot.importance(
    importance_matrix = imp_xgb,
    top_n = min(20, nrow(imp_xgb))
  )

  dev.off()

  # ========================================================
  # SVM LINEAR
  # ========================================================

  custos <- c(0.01, 0.1, 1)

  # Usar exatamente os mesmos folds definidos para todos os modelos
  folds_svm <- folds_validacao

  resultados_cv_svm <- data.frame()

  for(custo in custos){
    for(j in seq_along(folds_svm)){
      idx_val <- folds_svm[[j]]
      idx_treino <- setdiff(seq_len(nrow(x_train)), idx_val)

      dados_treino_fold <- x_train[idx_treino, , drop = FALSE]
      dados_validacao_fold <- x_train[idx_val, , drop = FALSE]

      # Remover variáveis constantes apenas dentro do fold de treinamento
      variancia_zero_fold <- vapply(
        dados_treino_fold,
        function(x){
          v <- var(x, na.rm = TRUE)
          is.na(v) || v == 0
        },
        logical(1)
      )

      if(any(variancia_zero_fold)){
        dados_treino_fold <- dados_treino_fold[, !variancia_zero_fold, drop = FALSE]
        dados_validacao_fold <- dados_validacao_fold[, !variancia_zero_fold, drop = FALSE]
      }

      preproc_fold <- caret::preProcess(
        dados_treino_fold,
        method = c("center", "scale")
      )

      x_treino_fold <- predict(
        preproc_fold,
        dados_treino_fold
      ) |>
        as.matrix()

      x_validacao_fold <- predict(
        preproc_fold,
        dados_validacao_fold
      ) |>
        as.matrix()

      storage.mode(x_treino_fold) <- "double"
      storage.mode(x_validacao_fold) <- "double"

      modelo_fold_svm <- LiblineaR::LiblineaR(
        data = x_treino_fold,
        target = y_train[idx_treino],
        type = 11,
        cost = custo,
        svr_eps = 0.1,
        verbose = FALSE
      )

      pred_fold_svm <- predict(
        modelo_fold_svm,
        x_validacao_fold
      )$predictions

      resultados_cv_svm <- rbind(
        resultados_cv_svm,
        data.frame(
          Custo = custo,
          Fold = names(folds_svm)[j],
          RMSE = sqrt(
            mean(
              (y_train[idx_val] - pred_fold_svm)^2,
              na.rm = TRUE
            )
          ),
          MAE = mean(
            abs(y_train[idx_val] - pred_fold_svm),
            na.rm = TRUE
          )
        )
      )
    }
  }

  resumo_svm <- resultados_cv_svm |>
    dplyr::group_by(Custo) |>
    dplyr::summarise(
      RMSE_Medio = mean(RMSE, na.rm = TRUE),
      RMSE_DP = sd(RMSE, na.rm = TRUE),
      MAE_Medio = mean(MAE, na.rm = TRUE),
      MAE_DP = sd(MAE, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::arrange(RMSE_Medio)

  write.csv(
    resultados_cv_svm,
    "Models/SVM_CrossValidation_Detailed.csv",
    row.names = FALSE
  )

  write.csv(
    resumo_svm,
    "Models/SVM_CrossValidation_Summary.csv",
    row.names = FALSE
  )

  melhor_custo <- resumo_svm$Custo[1]

  preproc_svm_final <- caret::preProcess(
    x_train,
    method = c("center", "scale")
  )

  x_train_svm <- predict(
    preproc_svm_final,
    x_train
  ) |>
    as.matrix()

  x_test_svm <- predict(
    preproc_svm_final,
    x_test
  ) |>
    as.matrix()

  storage.mode(x_train_svm) <- "double"
  storage.mode(x_test_svm) <- "double"

  modelo_svm <- LiblineaR::LiblineaR(
    data = x_train_svm,
    target = y_train,
    type = 11,
    cost = melhor_custo,
    svr_eps = 0.1,
    verbose = FALSE
  )

  pred_svm <- predict(
    modelo_svm,
    x_test_svm
  )$predictions

  met_svm <- calc_metrics(y_test, pred_svm)
  met_svm$Modelo <- "SVM_Linear"

  saveRDS(
    modelo_svm,
    "Models/modelo_svm.rds"
  )

  saveRDS(
    preproc_svm_final,
    "Models/preprocessamento_svm.rds"
  )

  # ========================================================
  # RESULTADOS DO SISTEMA
  # ========================================================

  resultados_finais <- dplyr::bind_rows(
    met_lm,
    met_rf,
    met_xgb,
    met_svm
  ) |>
    dplyr::select(Modelo, dplyr::everything()) |>
    dplyr::arrange(dplyr::desc(R2))

  comparacao_principal <- resultados_finais |>
    dplyr::transmute(
      Modelo,
      R2 = round(R2, 3),
      RMSE = round(RMSE, 2),
      MAE = round(MAE, 2),
      MAPE = round(MAPE, 2),
      MBE = round(MBE, 3)
    )

  write.csv(
    resultados_finais,
    "Models/All_Models_Performance.csv",
    row.names = FALSE
  )

  write.csv(
    comparacao_principal,
    "Tables/Table_Final_Model_Comparison.csv",
    row.names = FALSE
  )

  plot_obs_pred(
    y_test,
    pred_rf,
    "Random_Forest",
    "Figures/MachineLearning/Random_Forest_ObsPred.png"
  )

  plot_obs_pred(
    y_test,
    pred_xgb,
    "XGBoost",
    "Figures/MachineLearning/XGBoost_ObsPred.png"
  )

  plot_obs_pred(
    y_test,
    pred_svm,
    "SVM_Linear",
    "Figures/MachineLearning/SVM_Linear_ObsPred.png"
  )

  predicoes_teste <- data.frame(
    Observado = y_test,
    Regressao_Linear = pred_lm,
    Random_Forest = pred_rf,
    XGBoost = pred_xgb,
    SVM_Linear = pred_svm
  )

  write.csv(
    predicoes_teste,
    "Models/Predicoes_Conjunto_Teste.csv",
    row.names = FALSE
  )

  saveRDS(
    list(
      train = train,
      test = test,
      x_train = x_train,
      x_test = x_test,
      y_train = y_train,
      y_test = y_test,
      dummy = dummy,
      folds_treino = folds_treino,
      folds_validacao = folds_validacao,
      controle_cv = ctrl
    ),
    "Objetos/objetos_modelagem.rds"
  )

  print(comparacao_principal)
  invisible(resultados_finais)
}

# ==========================================================
# BLOCO 4 - EXECUÇÃO DOS DOIS SISTEMAS
# ==========================================================

resultados_organic <- analisar_sistema("organic")
resultados_inorganic <- analisar_sistema("inorganic")

# ==========================================================
# BLOCO 5 - COMPARAÇÃO FINAL
# ==========================================================

comparacao_sistemas <- dplyr::bind_rows(
  resultados_organic |>
    dplyr::mutate(Sistema = "Organic", .before = 1),
  resultados_inorganic |>
    dplyr::mutate(Sistema = "Inorganic", .before = 1)
)

pasta_comparacao <- file.path(
  pasta_banco,
  "Analise_Organic_Inorganic"
)

dir.create(
  pasta_comparacao,
  showWarnings = FALSE,
  recursive = TRUE
)

write.csv(
  comparacao_sistemas,
  file.path(
    pasta_comparacao,
    "Comparacao_Completa_Organic_Inorganic.csv"
  ),
  row.names = FALSE
)

comparacao_principal_sistemas <- comparacao_sistemas |>
  dplyr::transmute(
    Sistema,
    Modelo,
    R2 = round(R2, 3),
    RMSE = round(RMSE, 2),
    MAE = round(MAE, 2),
    MSE = round(MSE, 2),
    MAPE = round(MAPE, 2),
    MBE = round(MBE, 3)
  )

write.csv(
  comparacao_principal_sistemas,
  file.path(
    pasta_comparacao,
    "Tabela_Comparacao_Organic_Inorganic.csv"
  ),
  row.names = FALSE
)

print(comparacao_principal_sistemas)

cat(
  "\nANÁLISE CONJUNTA ORGANIC E INORGANIC FINALIZADA\n"
)



# ==========================================================
# BLOCO 6 - COMPARAÇÃO DA INFERÊNCIA CLÁSSICA
# ==========================================================

resumo_inferencia_organic <- read.csv(
  file.path(
    pasta_banco,
    "Analise_organic",
    "Models",
    "LM_Resumo_Ajuste.csv"
  ),
  check.names = FALSE
)

resumo_inferencia_inorganic <- read.csv(
  file.path(
    pasta_banco,
    "Analise_inorganic",
    "Models",
    "LM_Resumo_Ajuste.csv"
  ),
  check.names = FALSE
)

comparacao_inferencia <- dplyr::bind_rows(
  resumo_inferencia_organic,
  resumo_inferencia_inorganic
)

write.csv(
  comparacao_inferencia,
  file.path(
    pasta_comparacao,
    "Tabela_Inferencia_Classica_Organic_Inorganic.csv"
  ),
  row.names = FALSE
)

anova_organic <- read.csv(
  file.path(
    pasta_banco,
    "Analise_organic",
    "Models",
    "LM_ANOVA_Classica.csv"
  ),
  check.names = FALSE
) |>
  dplyr::mutate(Sistema = "organic", .before = 1)

anova_inorganic <- read.csv(
  file.path(
    pasta_banco,
    "Analise_inorganic",
    "Models",
    "LM_ANOVA_Classica.csv"
  ),
  check.names = FALSE
) |>
  dplyr::mutate(Sistema = "inorganic", .before = 1)

anova_dois_sistemas <- dplyr::bind_rows(
  anova_organic,
  anova_inorganic
)

write.csv(
  anova_dois_sistemas,
  file.path(
    pasta_comparacao,
    "ANOVA_Classica_Organic_Inorganic.csv"
  ),
  row.names = FALSE
)

coef_sig_organic <- read.csv(
  file.path(
    pasta_banco,
    "Analise_organic",
    "Models",
    "LM_Coeficientes_Agronomicos_Significativos.csv"
  ),
  check.names = FALSE
) |>
  dplyr::mutate(Sistema = "organic", .before = 1)

coef_sig_inorganic <- read.csv(
  file.path(
    pasta_banco,
    "Analise_inorganic",
    "Models",
    "LM_Coeficientes_Agronomicos_Significativos.csv"
  ),
  check.names = FALSE
) |>
  dplyr::mutate(Sistema = "inorganic", .before = 1)

coef_sig_dois_sistemas <- dplyr::bind_rows(
  coef_sig_organic,
  coef_sig_inorganic
)

write.csv(
  coef_sig_dois_sistemas,
  file.path(
    pasta_comparacao,
    "Coeficientes_Agronomicos_Significativos_Organic_Inorganic.csv"
  ),
  row.names = FALSE
)

cat("\n==========================================================\n")
cat("COMPARAÇÃO DA INFERÊNCIA CLÁSSICA\n")
cat("==========================================================\n\n")
print(comparacao_inferencia)

cat("\nVariáveis agronômicas significativas a 5%:\n\n")
print(coef_sig_dois_sistemas)

cat(
  "\nANÁLISE CONJUNTA ORGANIC E INORGANIC FINALIZADA COM SUCESSO.\n"
)

# ==========================================================
# FIM
# ==========================================================
