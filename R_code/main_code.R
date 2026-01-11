wine_data <- read.csv("wine.data", header = FALSE)
head(wine_data)

cat(readLines("wine.names"), sep = "\n")

# Присваиваем осмысленные имена столбцам
colnames(wine_data) <- c("Class", "Alcohol", "Malic_acid", "Ash", 
                         "Alcalinity_of_ash", "Magnesium", "Total_phenols", 
                         "Flavanoids", "Nonflavanoid_phenols", "Proanthocyanins", 
                         "Color_intensity", "Hue", "OD280_OD315", "Proline")

# Превращаем целевую переменную 'Class' в фактор (категорию)
wine_data$Class <- as.factor(wine_data$Class)
wine_classes <- wine_data[, 1]
#Реализация Distributed principal component analysis
X <- as.matrix(wine_data[, 2:14])
print(dim(X))
#Mean for each column and standart otkloneniye
X_mean = colMeans(X)
X_sd <- apply(X, 2, sd)
#(X-X_mean) / X_sd
Xc <- scale(X, center = TRUE, scale = TRUE)
Xc <- as.matrix(Xc)
#SVD разложение
SVD_res <- svd(Xc)
U_hat <-SVD_res$u
V_hat <-SVD_res$v
Lambda_diag <-SVD_res$d

#Xc = ULVt = ZVt => Z = XcV

Z <- Xc %*% V_hat 
#Мы получили Z - по факту те же вина, но в новой системе координат




# область рисования: 1 строка, 2 столбца
par(mfrow = c(1, 2))


plot(X[, 1], X[, 10], 
     col = wine_classes, 
     pch = 19,
     main = "До PCA (Исходные признаки)",
     xlab = "Алкоголь", 
     ylab = "Интенсивность цвета")
grid()


plot(Z[, 1], Z[, 2], 
     col = wine_classes, 
     pch = 19,
     main = "После PCA (Компоненты Z)",
     xlab = "Главная компонента Z1", 
     ylab = "Главная компонента Z2")
grid()
par(mfrow = c(1, 1))

# 1. Считаем дисперсии
eigenvalues <- (Lambda_diag) / (nrow(Xc) - 1)

# 2. Вычисляем долю
prop_variance <- eigenvalues / sum(eigenvalues) * 100
print(prop_variance)
# 3. Визуализируем важность (Scree Plot)
barplot(prop_variance, 
        main = "Важность компонент (Раздел 1.1)",
        xlab = "Главные компоненты", 
        ylab = "Доля объясненной дисперсии (%)",
        col = "turquoise", names.arg = 1:length(prop_variance))



#Optimal subset selection

#List of notations:
#Number of samples n
#Number of partition K
#Number of principal components m
#Number of subgroups L
#Number of variables p

n <- nrow(wine_data)
K <- 5
m <- 4
p <- ncol(X)

# Перемешивание по классам
set.seed(42)
groups <- sample(rep(1:K, length.out = n))

# formula(1.6) 
# Список для хранения ковариационных матриц Sigma_tilde
Sigma_tilde_list <- list()

for ( k in 1:K){
  X_ik <- X[groups == k, ]
  n_ik <- nrow(X_ik)
  
  Xc_ik <- scale(X_ik, center = TRUE, scale = TRUE)
  #Разложение в SVD
  svd_ik <- svd(Xc_ik)
  V_ik <- svd_ik$v
  #Поиск Хтильда, которая я-ся аппроксимацией Х
  #Размерность не меняется, но ее ранг равен m //типа формула 1.7
  X_tilde_ik <- svd_ik$u[, 1:m] %*% diag(svd_ik$d[1:m]) %*% t(svd_ik$v[, 1:m])
  
  
  Sigma_tilde_ik <- (1/(n_ik - 1)) * (t(X_tilde_ik) %*% X_tilde_ik) 
  Sigma_tilde_list[[k]] <- Sigma_tilde_ik
}


sum_Sigma <- matrix(0, nrow = p, ncol = p)
#formula 1.5
for (k in 1:K){
  sum_Sigma <- sum_Sigma + Sigma_tilde_list[[k]]
}
Sigma_bar_K <- sum_Sigma / K

eigen_global <- eigen(Sigma_bar_K)
V_global_m <- eigen_global$vectors[, 1:m]

# 1. Проекция на глобальные компоненты (базис V_global_m)
# Используем центрированную матрицу Xc (из раздела 1.1)
Z_dist <- Xc %*% V_global_m

# 2. Подготовка данных для визуализации (ggplot2)
library(ggplot2)

df_dist <- data.frame(
  PC1 = Z_dist[, 1],
  PC2 = Z_dist[, 2],
  Class = wine_classes # Используем сохраненные ранее классы
)

# 3. Визуализация результата Distributed PCA (Раздел 1.2)
ggplot(df_dist, aes(x = PC1, y = PC2, color = Class)) +
  geom_point(size = 3, alpha = 0.8) +
  theme_minimal() +
  labs(
    title = paste("Distributed PCA (K =", K, ", m =", m, ")"),
    x = "Global Principal Component 1",
    y = "Global Principal Component 2",
    color = "Класс вина"
  ) +
  scale_color_brewer(palette = "Set1")

 
cat("Размерность глобальной проекционной матрицы:", dim(V_global_m), "\n")


# 1. Функция для расчета среднеквадратичной ошибки (MSE)
calc_reconstruction_error <- function(original, projection_matrix) {
  # Восстанавливаем данные: X_hat = X * V * V^T
  reconstructed <- original %*% projection_matrix %*% t(projection_matrix)
  # Считаем средний квадрат разности
  mean((original - reconstructed)^2)
}

# 2. Ошибка для классического PCA 
# Берем первые m векторов из полного SVD
V_classic_m <- V_hat[, 1:m]
error_classic <- calc_reconstruction_error(Xc, V_classic_m)

# 3. Ошибка для Distributed PCA (наш базис V_global_m)
error_dist <- calc_reconstruction_error(Xc, V_global_m)

# 4. Вывод результатов
cat("\n--- Сравнение точности ---\n")
cat("Ошибка классического PCA:   ", round(error_classic, 6), "\n")
cat("Ошибка Distributed PCA:     ", round(error_dist, 6), "\n")
cat("Разница (потеря точности):  ", round(error_dist - error_classic, 6), "\n")

# 5. Сравнение самих векторов (Косинусное сходство)
# Насколько направление первой компоненты совпало?
cos_sim <- abs(sum(V_classic_m[,1] * V_global_m[,1]))
cat("Сходство первой компоненты: ", round(cos_sim * 100, 2), "%\n")



#Кол-во подгрупп
L <- 3
Sigma_R_List <- list()
for (k in 1:K) {
  Xc_ik <- Xc[groups == k, ]
  n_ik <- nrow(Xc_ik)
  
  #Step 1 Dividing Matrix X
  sub_groups <- sample (rep(1:L, length.out = n_ik))

  X_ikl_list <- list()

  for(l in 1:L){
  
    X_ikl_list[[l]] <- Xc_ik[sub_groups ==l, ]
  
  }

  #Step 2 Computing and QR

  R_list_0 <- list()

  for (l in 1:L){
  
    X_ikl_c <- X_ikl_list[[l]]
    n_l <- nrow(X_ikl_c)
  
    Sigma_hat_ikl = (1/(n_l-1)) * t(X_ikl_c) %*% X_ikl_c 
  
    qr_obj <- qr(X_ikl_c)
    R_ikl_0 <-qr.R(qr_obj)
    R_list_0[[l]] <- R_ikl_0
  }

  
  #Step 3 & 4 объединение до победного 
 
  current_R_list <- R_list_0
  s <- 0

  while(length(current_R_list) > 1) {
    s <- s + 1
    next_R_list <- list()
    num_pairs <- floor(length(current_R_list) / 2)
  
    # Если есть пары для объединения
    if(num_pairs > 0) {
      for(i in 1:num_pairs) {
        # Берем матрицы парами 
        R1 <- current_R_list[[2*i - 1]]
        R2 <- current_R_list[[2*i]]
      
        
        combo <- rbind(R1, R2)
        qr_res <- qr(combo)
        next_R_list[[i]] <- qr.R(qr_res)
      }
    }
  
    # Если количество матриц было нечетным, переносим "остаток"
    if(length(current_R_list) %% 2 != 0) {
      next_R_list[[length(next_R_list) + 1]] <- current_R_list[[length(current_R_list)]]
    }
  
    current_R_list <- next_R_list
  }

  # Итоговая матрица R для узла k
  R_final_k <- current_R_list[[1]]

  #formula 2.3
  #средние векторы 
  means_list <- lapply(X_ikl_list, colMeans)

  n_l_vec <- sapply(X_ikl_list, nrow)

  #X_bar_Ik = sum(n_l * X_bar_Ikl) / n_ik //под формулой
  X_bar_Ik <- Reduce("+", mapply("*", means_list, n_l_vec, SIMPLIFY = FALSE)) / n_ik

  # блоки: sqrt(n_l) * (X_bar_Ikl - X_bar_Ik)
  blocks <- list()
  for(l in 1:L){
    vec <- means_list[[l]] - X_bar_Ik
    blocks[[l]] <- sqrt(n_l_vec[l]) * matrix(vec, nrow = 1)
  }

  top_part <- do.call(rbind, blocks)

  matrix_for_QR_from_2_3 <- rbind(top_part, R_final_k)
  final_QR_from_2_3 <-qr(matrix_for_QR_from_2_3)
  R_total_k <- qr.R(final_QR_from_2_3)

  #formula 2.4

  svd_R <- svd(R_total_k)
  V_hat_Ik_0 <- svd_R$v

  #from 2.5
  V_hat_Ik_0_m <- V_hat_Ik_0[, 1:m]

  #formula 2.6
  Sigma_R_Ik <- V_hat_Ik_0_m %*% t(V_hat_Ik_0_m)
  #Final
  
  Sigma_R_List[[k]] <- Sigma_R_Ik
  
}

Sigma_R_global <- Reduce('+', Sigma_R_List) / K

total_final_RDLPCA <- eigen(Sigma_R_global)
V_global <- total_final_RDLPCA$vectors[, 1:m]

Z_rdlpca <- as.matrix(Xc) %*% V_global

Z_standard <- Z


library(ggplot2)
library(gridExtra)

classes_factor <- as.factor(wine_data$Class)

# 2. Подготовка данных для стандартного PCA
df_standard <- data.frame(
  PC1 = Z[, 1], 
  PC2 = Z[, 2], 
  Class = classes_factor, 
  Method = "Standard PCA"
)

# 3. Подготовка данных для в RDLPCA
df_rdlpca <- data.frame(
  PC1 = Z_rdlpca[, 1], 
  PC2 = Z_rdlpca[, 2], 
  Class = classes_factor, 
  Method = "RDLPCA (Robust Distributed)"
)

# Функция для построения графиков
plot_func <- function(df, title) {
  ggplot(df, aes(x = PC1, y = PC2, color = Class)) +
    geom_point(alpha = 0.6, size = 2) +
    theme_minimal() +
    labs(title = title, x = "PC1", y = "PC2") +
    scale_color_brewer(palette = "Set1")
}

# Генерация и вывод
p1 <- plot_func(df_standard, "Стандартный PCA ")
p2 <- plot_func(df_rdlpca, "DLPCA")


grid.arrange(p1, p2, ncol = 2)




#Optimal subset selection criterion
#formula 2.7
all_lambdas <- total_final_RDLPCA$values
total_sum <- sum(all_lambdas)
threshold <- 0.90


curren_sum <- 0
m_optimal <- 0

for (i in 1:length(all_lambdas)){
  curren_sum <- curren_sum + all_lambdas[i]
  
  if((curren_sum / total_sum) >= threshold ){
    m_optimal <- i
    break
  }
}

cat("Оптимальное m:", m_optimal, "\n")

V_global_optimal <- total_final_RDLPCA$vectors[,1:m_optimal]

#Numerical Analysis



all_lambdas <- total_final_RDLPCA$values
total_sum <- sum(all_lambdas)


tr <- function(m) sum(diag(m))


Sigma_true <- (1/(nrow(Xc)-1)) * t(Xc) %*% Xc

#Расчет MSE для каждого метода
# Считаем среднюю ошибку по всем узлам K

mse_classic <- tr(t(Sigma_true - Sigma_true) %*% (Sigma_true - Sigma_true)) # Всегда 0 (эталон)

# Для Distributed PCA (DLPCA - формула 3.1)
mse_dlpca_vals <- sapply(1:K, function(k) {
  n_Ik <- sum(groups == k)
  diff <- Sigma_true - Sigma_tilde_list[[k]]
  (1 / (n_Ik - 1)) * tr(t(diff) %*% diff)
})

# Для Robust Distributed PCA (RDLPCA - формула 3.2)
mse_rdlpca_vals <- sapply(1:K, function(k) {
  n_Ik <- sum(groups == k)
  diff <- Sigma_true - Sigma_R_List[[k]]
  (1 / (n_Ik - 1)) * tr(t(diff) %*% diff)
})



results_table <- data.frame(
  Method = c("Standard PCA (Full)", "Distributed PCA ", " DLPCA "),
  Average_MSE = c(0, mean(mse_dlpca_vals), mean(mse_rdlpca_vals)),
  Complexity = c("High (O(np^2))", "Medium", "Low (QR-based)")
)

print(results_table)



library(ggplot2)
ggplot(results_table[-1,], aes(x = Method, y = Average_MSE, fill = Method)) +
  geom_bar(stat = "identity", width = 0.5) +
  theme_minimal() +
  labs(title = "Сравнение точности распределенных методов",
       y = "Mean Squared Error ") +
  scale_fill_brewer(palette = "Set2")



