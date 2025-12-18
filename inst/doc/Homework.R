## -----------------------------------------------------------------------------
library(knitr)  
x=rnorm(100, mean=0, sd=1)
y=1+2*x+rnorm(100,mean=0,sd=1)
data=data.frame(x,y)
knitr::kable(head(data, 5), caption = "Randomly generated dataset")

## -----------------------------------------------------------------------------
model=lm(y~x,data=data)
summary(model)

## -----------------------------------------------------------------------------
coefficients <- coef(model)
print("Estimated regression coefficients:")
print(coefficients)

## -----------------------------------------------------------------------------
library(ggplot2)
ggplot(data,aes(x=x,y=y))+
  geom_point(color='red',alpha=0.6)+
  geom_line(aes(y=predict(model,data)),color='blue',linewidth=1)+
  labs(
title = "Sample Points and Fitted Regression Line",
x = "Independent variable x",
y = "Response variable y"
)

## -----------------------------------------------------------------------------
library(knitr)  
x=rnorm(50,mean=0,sd=1)
y=rnorm(50,mean=2,sd=1)
data=data.frame(x,y)
knitr::kable(head(data, 5), caption = "Randomly generated dataset")

## -----------------------------------------------------------------------------
mu=mean(x)
sigma=sd(x)
low_control=mu-3*sigma
up_control=mu+3*sigma
print(up_control)
print(low_control)

## -----------------------------------------------------------------------------
library(ggplot2)
control_data=data.frame(sample=1:50,value=y)
ggplot(control_data,aes(x=sample,y=value))+
  geom_point(color='blue',size=2,alpha=0.8)+
  geom_hline(yintercept = up_control,color='red',linewidth=1,linetype="solid")+
  geom_hline(yintercept = low_control,color='red',linewidth=1,linetype="solid")
labs(
title = "Control Chart",
x = "Sample index",
y = "Observed value",
caption = paste0(
"Upper control limit: ", round(up_control, 3),
" | Lower control limit: ", round(low_control, 3)
)
)

## -----------------------------------------------------------------------------
library(ks)  
library(knitr)
library(pracma)
n=100
lambda=1
x=rexp(n,rate=lambda)
data=data.frame(x)
knitr::kable(head(data, 5), caption = "Randomly generated dataset")

## -----------------------------------------------------------------------------
kernels=c("gaussian", "epanechnikov", "rectangular")
bandwidth=c("default"=n^(-1/5),"narrow"=0.5*n^(-1/5),"wide"=2*n^(-1/5))
print(bandwidth)

## -----------------------------------------------------------------------------
density_results <- data.frame(
  x = numeric(),
  density = numeric(),
  kernel = character(),
  bandwidth_type = character(),
  bandwidth_value = numeric(),
  check.names = FALSE 
)

for (kernel in kernels) {
  for (bw_type in names(bandwidth)) {
    bw_value <- bandwidth[bw_type]
    
    kde <- density(
      x = data$x,
      kernel = kernel,
      bw = bw_value,  
      from = 0, 
      to = max(data$x) * 1.2
    )
    
    temp <- data.frame(
      x = kde$x,
      density = kde$y,
      kernel = kernel,
      bandwidth_type = bw_type,
      bandwidth_value = bw_value,
      row.names = NULL 
    )
    
    density_results <- rbind(density_results, temp)
  }
}

## -----------------------------------------------------------------------------
true_density <- function(x) {
  lambda <- 1
  ifelse(x >= 0, lambda * exp(-lambda * x), 0)
}

mise_results <- data.frame(
  kernel = character(),
  bandwidth_type = character(),
  bandwidth_value = numeric(),
  mise = numeric(),
  stringsAsFactors = FALSE
)

unique_kernels <- unique(density_results$kernel)
unique_bw_types <- unique(density_results$bandwidth_type)

for (kernel in unique_kernels) {
  for (bw_type in unique_bw_types) {
    subset_data <- density_results[
      density_results$kernel == kernel & 
      density_results$bandwidth_type == bw_type, 
    ]
    
    squared_error <- (subset_data$density - true_density(subset_data$x))^2
    mise <- trapz(subset_data$x, squared_error) 
    bw_value <- unique(subset_data$bandwidth_value)
    
    mise_results <- rbind(mise_results, data.frame(
      kernel = kernel,
      bandwidth_type = bw_type,
      bandwidth_value = round(bw_value, 4),
      mise = round(mise, 6)
    ))
  }
}

mise_results <- mise_results[order(mise_results$mise), ]
cat("Table: different methods\n")
knitr::kable(
  mise_results, 
  caption = "Comparison of MISE for different kernel and bandwidth combinations"
)

## -----------------------------------------------------------------------------
set.seed(12345)
n <- 1000
sigma <- c(0.5, 1, 2, 4)
u <- runif(n)  

par(mfrow = c(2, 2), mar = c(4, 4, 3, 1)) 

for (i in 1:4) {
  x_i <- sigma[i] * sqrt(2 * log(1 / (1 - u)))
  
  main_title <- bquote(f(x) ~ "，" ~ sigma == .(sigma[i]))
  hist(
    x_i,
    prob = TRUE,         
    main = main_title,    
    xlab = "x", 
    ylab = "density",
    col = "lightblue", 
    border = "white"
  )
  
  x_seq <- seq(min(x_i), max(x_i), length.out = 100)
  lines(x_seq, (x_seq / sigma[i]^2) * exp(-x_seq^2 / (2 * sigma[i]^2)), 
        col = "red", lwd = 2)
}

par(mfrow = c(1, 1))



## -----------------------------------------------------------------------------
set.seed(12345)
n=1000
x=c(0:4)
p=c(0.1,0.2,0.2,0.2,0.3)
cp=cumsum(p)
u=runif(n)
r=x[findInterval(u,cp)+1]
ct=table(r)
prob=prop.table(ct)
freq_table=data.frame(
  X=names(ct),
  frequency=as.vector(prob)
)
print(freq_table)

## -----------------------------------------------------------------------------
set.seed(12345)
n=1000
r=sample(0:4,size=n,replace = TRUE, prob=c(0.1,0.2,0.2,0.2,0.3))
ct=table(r)
prob=prop.table(ct)
freq_table=data.frame(
  X=names(ct),
  frequency=as.vector(prob)
)
print(freq_table)

## -----------------------------------------------------------------------------
set.seed(1234)
a <- 3
b <- 2

beta_val <- beta(a, b)

mode_x <- (a - 1) / (a + b - 2)

peak_density <- (mode_x^(a-1) * (1 - mode_x)^(b-1)) / beta_val

x <- seq(0, 1, length.out = 1000)
y <- dbeta(x, a, b)

plot(x, y, type = "l", lwd = 2, col = "blue",
     main = paste0("Beta(", a, ",", b, ") Density & Peak Value"),
     xlab = "x", ylab = "Density", ylim = c(0, peak_density * 1.1))

abline(h = peak_density, col = "red", lty = 2, lwd = 2)



## -----------------------------------------------------------------------------
set.seed(1234)
n=1000
N=2*n
u=runif(N)
x=runif(N)
y=x[27*x^(2)*(1-x)/4>u][1:n]

hist(y, prob = TRUE, breaks = 30, col = "lightblue", border = "white",
     main = "Histogram of y and Beta(3,2) Density",
     xlab = "Value", ylab = "Density")

x_seq <- seq(0, 1, length.out = 1000)
lines(x_seq, dbeta(x_seq, shape1 = 3, shape2 = 2), 
      col = "red", lwd = 2)

legend("topright", legend = c("Sample Histogram", "Beta(3,2) Density"),
       col = c("lightblue", "red"), lty = c(1, 1), lwd = c(10, 2), cex = 0.7,        # 文字大小缩小为默认的80%
       pt.cex = 0.8)


## -----------------------------------------------------------------------------
set.seed(1234)
n=1000
x_1=rnorm(n,mean = 0,sd=1)
x_2=rnorm(n,mean = 3,sd=1)
r=sample(c(0,1),n,replace=TRUE,prob=c(0.25,0.75))
z=r*x_1+(1-r)*x_2

hist(z, prob = TRUE, breaks = 30, col = "lightblue", border = "white",
     main = "Histogram of Mixed Normal Distribution",
     xlab = "Value", ylab = "Density")

x_seq <- seq(min(z) - 1, max(z) + 1, length.out = 1000)

mixed_density <- 0.75 * dnorm(x_seq, mean = 0, sd = 1) + 
                 0.25 * dnorm(x_seq, mean = 3, sd = 1)
lines(x_seq, mixed_density, col = "red", lwd = 2)

legend("topright", legend = c("Sample Histogram", "True Mixed Density"),
       col = c("lightblue", "red"), lty = c(1, 1), lwd = c(10, 2),
       cex = 0.8) 

## -----------------------------------------------------------------------------
set.seed(1234)
n=1000
x_1=rnorm(n,mean = 0,sd=1)
x_2=rnorm(n,mean = 3,sd=1)
p_1=c(0.35,0.4,0.45,0.5,0.55,0.6,0.65,0.7,0.75,0.8)


for(i in 1:10){
p=p_1[i]
r=sample(c(0,1),n,replace=TRUE,prob=c(1-p,p))
z=r*x_1+(1-r)*x_2

hist(z, prob = TRUE, breaks = 30, col = "lightblue", border = "white",
          main = bquote("Histogram of Mixed Normal Distribution (" ~ p == .(p) ~ ")"),
     xlab = "Value", ylab = "Density")

x_seq <- seq(min(z) - 1, max(z) + 1, length.out = 1000)

mixed_density <- p * dnorm(x_seq, mean = 0, sd = 1) + 
                 (1-p) * dnorm(x_seq, mean = 3, sd = 1)
lines(x_seq, mixed_density, col = "red", lwd = 2)

legend("topright", legend = c("Sample Histogram", "True Mixed Density"),
       col = c("lightblue", "red"), lty = c(1, 1), lwd = c(10, 2),
       cex = 0.8) 
}

## -----------------------------------------------------------------------------
set.seed(1234)
n=1000
r=4
beta=2
Lambda=rgamma(n,r,beta)
Y=rpois(n,Lambda)
hist(Y, prob = TRUE, breaks = 30, col = "lightblue", border = "white",
          main = bquote("Histogram of Mixed Distribution of Y"),
     xlab = "Value", ylab = "Density")

## -----------------------------------------------------------------------------
fast_sort = function(x) {
  counter <<- counter + 1
  if (length(x) <= 1) {
    return(x)
  }
  
  pivot_index <- sample(seq_along(x), 1)
  pivot <- x[pivot_index]
  
  left <- x[x < pivot]
  right <- x[x > pivot]

return(c(fast_sort(left), pivot, fast_sort(right)))
}

## -----------------------------------------------------------------------------
sample_size=c(10000,2*10000,4*10000,6*10000,8*10000)
a=numeric(length(sample_size))
trial_number=1000
set.seed(123)
for (k in seq_along(sample_size)) {
  n <- sample_size[k]
  cat("\n n =", n, "\n")
  trial_counter <- numeric(trial_number)

  for (i in seq_len(trial_number)) {
    counter <- 0          
    x <- sample.int(n)      
    fast_sort(x)
    trial_counter[i] <- counter
  }

  a[k] <- mean(trial_counter)  
  cat("  (a[", k, "]) = ", a[k], "\n", sep = "")
}

names(a) <- paste0("n=", sample_size)
print(a)

## -----------------------------------------------------------------------------
t <- sample_size * log(sample_size)

df <- data.frame(
  n = sample_size,
  a = a,
  t = t
)

fit <- lm(a ~ t, data = df)
summary(fit)   
plot(df$t, df$a,
     main = "Scatter plot with regression line",
     xlab = "t = n log(n)",
     ylab = "Average fast_sort calls (a_n)",
     pch = 19, col = "blue")

abline(fit, col = "red", lwd = 2)

text(df$t, df$a, labels = df$n, pos = 4, cex = 0.8, col = "darkgreen")

## -----------------------------------------------------------------------------
library(rbenchmark)

sample_size <- c(10000, 2*10000, 4*10000, 6*10000, 8*10000)
a <- numeric(length(sample_size))   
trial_number <- 1000
set.seed(123)

for (k in seq_along(sample_size)) {
  n <- sample_size[k]
  cat("\n n =", n, "\n")
  

  bm <- benchmark(
    sort(sample.int(n)), 
    replications = trial_number,
    columns = c("test", "replications", "elapsed")
  )
  
  a[k] <- bm$elapsed / trial_number
  cat("  a[", k, "] = ", a[k], "\n", sep = "")
}

names(a) <- paste0("n=", sample_size)
print(a)

t <- sample_size * log(sample_size)
df <- data.frame(
  n = sample_size,
  a = a,
  t = t
)

fit <- lm(a ~ t, data = df)
summary(fit)

plot(df$t, df$a,
     main = "Scatter plot with regression line",
     xlab = "t = n log(n)",
     ylab = "Average sort() time (seconds)",
     pch = 19, col = "blue")

abline(fit, col = "red", lwd = 2)
text(df$t, df$a, labels = df$n, pos = 4, cex = 0.8, col = "darkgreen")


## -----------------------------------------------------------------------------
set.seed(123)
n=1000
u=runif(n)
f=u^4
g=u^2*(1-u)^2
mean=mean(f)
cstar=-cov(f,g)/var(f)
print(c(mean,cstar))

## -----------------------------------------------------------------------------
set.seed(123)
m=10000
value=c(0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9)
F_vec <- numeric(length(value))
for (k in seq_along(value)) {
  x <- value[k]
  u <- runif(m, 0, x)          
  f <- u^4
  g <- u^2 * (1 - u)^2
  T <- x * g + cstar * (f - mean(f))
  theta1 <- mean(T)
  F <- 30 * theta1
  F_vec[k] <- F 
}
print(F_vec)

## -----------------------------------------------------------------------------
set.seed(123)
pbeta_vec <- pbeta(value, shape1 = 3, shape2 = 3)

df_compare <- data.frame(
  x = value,
  Simulation = F_vec,
  PBeta = pbeta_vec
)

print(df_compare)

## -----------------------------------------------------------------------------
set.seed(1234)
n=10000
u=runif(n)
g1=exp(u[1:n/2])
g2=exp(1-u[1:n/2])
Cov=cov(g1,g2)
Var1=var(g1+g2)
theta1=mean(g1+g2)/2
print(c(Cov,Var1))

## -----------------------------------------------------------------------------
g3=exp(u)
theta2=mean(g3)
print(c(theta1,theta2))
Var2=var(g3)
print(c(Var1,Var2,Var1/Var2))

## -----------------------------------------------------------------------------
f1 <- function(x) exp(1/2) * x * exp(-x^2/2)
f2 <- function(x) 1 / (x^2)
g  <- function(x) (x^2 / sqrt(2*pi)) * exp(-x^2/2)

x <- seq(1, 10, length.out = 1000)

plot(x, f1(x), type = "l", col = "red", lwd = 2,
     ylim = c(0, max(f1(x), f2(x), g(x))),
     xlab = "x", ylab = "Function value",
     main = "f1(x), f2(x), g(x) on (1,10)")
lines(x, f2(x), col = "blue", lwd = 2)
lines(x, g(x), col = "darkgreen", lwd = 2)
legend("topright", legend = c("f1(x)", "f2(x)", "g(x)"),
       col = c("red","blue","darkgreen"), lwd = 2)

x2=seq(1, 2, length.out = 1000)
plot(x2, f1(x2)/g(x2), type = "l", col = "purple", lwd = 2,
     ylim = c(0, max(f1(x2)/g(x2), f2(x2)/g(x2))),
     xlab = "x", ylab = "Ratio",
     main = "Ratios f1/g and f2/g on (1,10)")
lines(x, f2(x)/g(x), col = "orange", lwd = 2)
legend("topright", legend = c("f1(x)/g(x)", "f2(x)/g(x)"),
       col = c("purple","orange"), lwd = 2)


## -----------------------------------------------------------------------------
set.seed(12345)
n=10000
u=runif(n)
x1=sqrt(1-2*log(1-u))
theta_1=(x1^2 / sqrt(2*pi)) * exp(-x1^2/2)/(exp(1/2) * x1 * exp(-x1^2/2))
Var1=var(theta_1)
theta1=mean((x1^2 / sqrt(2*pi)) * exp(-x1^2/2)/(exp(1/2) * x1 * exp(-x1^2/2)))
x2=1/(1-u)
theta_2=(x2^2 / sqrt(2*pi)) * exp(-x2^2/2)/(1 / (x2^2))
Var2=var(theta_2)
theta2=mean((x2^2 / sqrt(2*pi)) * exp(-x2^2/2)/(1 / (x2^2)))
print(c(theta1,theta2))
print(c(Var1,Var2))

## -----------------------------------------------------------------------------
set.seed(12345)
M <- 10000        
k <- 5              
n <- M / k         

f <- function(x)  exp(-x) / (1 + x^2) * (x > 0 & x < 1)

theta_hat <- numeric(k)  
var_hat <- numeric(k)     

for (j in 1:k) {
  a <- (j - 1) / k
  b <- j / k
  U <- runif(n, a, b)
  Y <- (1 / k) * f(U)
  theta_hat[j] <- mean(Y)
  var_hat[j] <- var(Y) 
}

theta_strat <- sum(theta_hat)
var_strat <- sum(var_hat)
se_strat <- sqrt(var_strat)

cat("Stratified importance sampling estimate:", theta_strat, "\n")
cat("Estimated standard error:", se_strat, "\n")


## -----------------------------------------------------------------------------
set.seed(123)
n=c(10,20,30,40,50) 
alpha=0.05
m=1000
mu0=500
sigma=100 
mu <- c(seq(450, 650, 10)) 
M <- length(mu)
power=mat <- matrix(0, nrow = length(n), ncol = M) 
for(i in 1:length(n)){ 
  p.hat=numeric(M) 
  for(j in 1:M){ 
    p1=numeric(m) 
    for(k in 1:m){ 
      X=rnorm(n[i],mu[j],sigma) 
      ttest <- t.test(X, alternative = "greater", mu = mu0)
      p1[k] <- ttest$p.value } 
    p.hat[j]=mean(p1<alpha)} 
  power[i,]=p.hat}


library(ggplot2)
library(reshape2)

df <- data.frame(mu = mu, t(power))
colnames(df)[-1] <- paste0("n=", n)
df_long <- melt(df, id.vars = "mu", variable.name = "SampleSize", value.name = "Power")

ggplot(df_long, aes(x = mu, y = Power, color = SampleSize)) +
  geom_line(size = 1.2) +
  geom_hline(yintercept = 0.05, linetype = "dashed", color = "gray") +
  labs(title = "Power Curves for Different Sample Sizes",
       x = expression(mu), y = "Power") +
  theme_minimal(base_size = 14)


## -----------------------------------------------------------------------------
set.seed(123)
mu0 <- 2
m <- 10000
n <- 20
df <- 2
alpha <- 0.05

UCL <- numeric(m)
LCL <- numeric(m)

for(i in 1:m){
  X <- rchisq(n, df)
  se <- sd(X) / sqrt(n) 
  LCL[i] <- mean(X) + se * qt(alpha/2, df = n-1)
  UCL[i] <- mean(X) + se * qt(1-alpha/2, df = n-1)
}

prob <- mean((mu0 > LCL) & (mu0 < UCL))
print(prob)

## -----------------------------------------------------------------------------
n <- 20
alpha <- .05
sigma=2
x <- rnorm(n, mean=0, sd=sigma)
UCL <- (n-1) * var(x) / qchisq(alpha, df=n-1)
prob=mean(sigma^2<UCL)
print(prob)

## -----------------------------------------------------------------------------
mu0 <- 1
n_vec <- c(20, 100, 1000)
alpha_vec <- c(0.5, 0.25, 0.1, 0.05)
m <- 10000 

coverage <- matrix(0, nrow = length(n_vec), ncol = length(alpha_vec),
                   dimnames = list(paste0("n=", n_vec),
                                   paste0("alpha=", alpha_vec)))

set.seed(123)  

for (i in seq_along(n_vec)) {
  n <- n_vec[i]
  for (j in seq_along(alpha_vec)) {
    alpha <- alpha_vec[j]
    
    count <- numeric(m) 
    for (k in 1:m) {
      X <- rchisq(n, df = 1)
      se <- sd(X)/sqrt(n)
      
      LCL <- mean(X) + se * qt(alpha/2, df = n-1)
      UCL <- mean(X) + se * qt(1-alpha/2, df = n-1)
      
      count[k] <- (mu0 > LCL) & (mu0 < UCL)
    }
    
    coverage[i, j] <- mean(count)
  }
}

print(coverage)


## -----------------------------------------------------------------------------
mu0 <- 1
n_vec <- c(20, 100, 1000)
alpha_vec <- c(0.5, 0.25, 0.1, 0.05)
m <- 10000 

coverage <- matrix(0, nrow = length(n_vec), ncol = length(alpha_vec),
                   dimnames = list(paste0("n=", n_vec),
                                   paste0("alpha=", alpha_vec)))

set.seed(123)  

for (i in seq_along(n_vec)) {
  n <- n_vec[i]
  for (j in seq_along(alpha_vec)) {
    alpha <- alpha_vec[j]
    
    count <- numeric(m) 
    for (k in 1:m) {
      X <- runif(n,0,2)
      se <- sd(X)/sqrt(n)
      
      LCL <- mean(X) + se * qt(alpha/2, df = n-1)
      UCL <- mean(X) + se * qt(1-alpha/2, df = n-1)
      
      count[k] <- (mu0 > LCL) & (mu0 < UCL)
    }
    
    coverage[i, j] <- mean(count)
  }
}

print(coverage)


## -----------------------------------------------------------------------------
mu0 <- 1
n_vec <- c(20, 100, 1000)
alpha_vec <- c(0.5, 0.25, 0.1, 0.05)
m <- 10000 

coverage <- matrix(0, nrow = length(n_vec), ncol = length(alpha_vec),
                   dimnames = list(paste0("n=", n_vec),
                                   paste0("alpha=", alpha_vec)))

set.seed(123)  

for (i in seq_along(n_vec)) {
  n <- n_vec[i]
  for (j in seq_along(alpha_vec)) {
    alpha <- alpha_vec[j]
    
    count <- numeric(m) 
    for (k in 1:m) {
      X <- rexp(n,1)
      se <- sd(X)/sqrt(n)
      
      LCL <- mean(X) + se * qt(alpha/2, df = n-1)
      UCL <- mean(X) + se * qt(1-alpha/2, df = n-1)
      
      count[k] <- (mu0 > LCL) & (mu0 < UCL)
    }
    
    coverage[i, j] <- mean(count)
  }
}

print(coverage)


## -----------------------------------------------------------------------------
N=1000
N0=950
N1=50
p0base=runif(N0,0,1)
p1base=rbeta(N1,0.1,1)
p0=sort(p0base)
p1=sort(p1base)
p0bon=p.adjust(p0,method = 'bonferroni')
p0bh=p.adjust(p0,method='fdr')
p1bon=p.adjust(p1,method = 'bonferroni')
p1bh=p.adjust(p1,method='fdr')
cat("Bonferroni_1：", head(p0bon, 10), "\n")
cat("B-H_1：", head(p0bh, 10), "\n")
cat("Bonferroni_2：", head(p1bon, 10), "\n")
cat("B-H_2：", head(p1bh, 10), "\n")

## -----------------------------------------------------------------------------
set.seed(123)
N <- 1000
N0 <- 950
N1 <- 50
m <- 10000
alpha <- 0.1

FWER_bon <- FDR_bon <- TPR_bon <- numeric(m)
FWER_bh <- FDR_bh <- TPR_bh <- numeric(m)

for (i in 1:m) {
  p0 <- runif(N0, 0, 1)
  p1 <- rbeta(N1, 0.1, 1)
  p <- c(p0, p1)
  truth <- c(rep(0, N0), rep(1, N1))
  
  p_bon <- p.adjust(p, method = "bonferroni")
  p_bh <- p.adjust(p, method = "fdr")
  
  reject_bon <- p_bon < alpha
  reject_bh <- p_bh < alpha
  
  FWER_bon[i] <- any(reject_bon & (truth == 0))
  FWER_bh[i] <- any(reject_bh & (truth == 0))
  
  FDR_bon[i] <- ifelse(sum(reject_bon) == 0, 0,
                       sum(reject_bon & (truth == 0)) / sum(reject_bon))
  FDR_bh[i] <- ifelse(sum(reject_bh) == 0, 0,
                      sum(reject_bh & (truth == 0)) / sum(reject_bh))
  
  TPR_bon[i] <- sum(reject_bon & (truth == 1)) / N1
  TPR_bh[i] <- sum(reject_bh & (truth == 1)) / N1
}

output <- matrix(c(mean(FWER_bon), mean(FDR_bon), mean(TPR_bon),
                   mean(FWER_bh), mean(FDR_bh), mean(TPR_bh)),
                 nrow = 3, byrow = FALSE,
                 dimnames = list(c("FWER", "FDR", "TPR"),
                                 c("Bonferroni correction", "B-H correction")))
print(output, digits = 4)


## -----------------------------------------------------------------------------
set.seed(123)
X=c(3,5,7,18,43,85,91,98,100,130,230,487)
B=10000
theta=mean(X)
thetaboot=numeric(B)
for(i in 1:B){
  xstar=sample(X,replace=TRUE)
  thetaboot[i]=mean(xstar)
}
round(c(bias=mean(thetaboot)-theta,sdboot=sd(thetaboot),sdsamp=mean(X)/sqrt(length(X))),3)

## -----------------------------------------------------------------------------
set.seed(123)
library(bootstrap)
data(scor)
n=nrow(scor)
SigmaMLE=(n-1)*cov(scor)/n
eig <- eigen(SigmaMLE)
theta<- eig$values[1] / sum(eig$values)
B=10000
thetaboot=numeric(B)
for(i in 1:B){
  indices <- sample(1:n, size = n, replace = TRUE)
  d <- scor[indices, ]
  Sigmaboot <- (n-1)/n * cov(d)
  eigboot <- eigen(Sigmaboot)
  thetaboot[i] <- eigboot$values[1] / sum(eigboot$values)
}
round(c(sample_theta=theta,bias=mean(thetaboot)-theta,sd=sd(thetaboot)),3)


## -----------------------------------------------------------------------------
set.seed(123)
library(boot)
lambda=2
n=c(5,10,20)
B=1000
m=1000
bias=numeric(length(n))
sd=numeric(length(n))
for(i in 1:length(n)){
  bootbias=numeric(m)
  bootsd=numeric(m)
  k=n[i]
  for(j in 1:m){
    X=rexp(k,rate=lambda)
    hatlambda=1/mean(X)
    boot_lambda=function(data=X,indices){
      1/mean(data[indices])
    }
    results=boot(data=X,statistic=boot_lambda,R=B)
    bootbias[j]=mean(results$t)- hatlambda
    bootsd[j]=sd(results$t)
  }
  bias[i]=mean(bootbias)
  sd[i]=mean(bootsd)
  
  print(round(c(sample_size=n[i],true_bias=lambda/(n[i]-1),boot_bias=bias[i],true_sd=lambda*n[i]/((n[i]-1)*sqrt(n[i]-2)),boot_sd=sd[i]),5))
}


## -----------------------------------------------------------------------------
set.seed(123)
library(bootstrap)
data(scor)
n <- nrow(scor)
SigmaMLE <- (n - 1) / n * cov(scor)
eig <- eigen(SigmaMLE)
theta_hat <- eig$values[1] / sum(eig$values)

theta_jack <- numeric(n)

for (i in 1:n) {
  d_minus_i <- scor[-i, ]  
  Sigma_i <- (n - 1) / (n - 1) * cov(d_minus_i) 
  eig_i <- eigen(Sigma_i)
  theta_jack[i] <- eig_i$values[1] / sum(eig_i$values)
}

theta_bar <- mean(theta_jack)
bias_jack <- (n - 1) * (theta_bar - theta_hat)
se_jack <- sqrt((n - 1) / n * sum((theta_jack - theta_bar)^2))

round(c(theta_hat = theta_hat, bias_jack = bias_jack, se_jack = se_jack), 4)


## -----------------------------------------------------------------------------
theta<- eig$values[1] / sum(eig$values)
B=10000
thetaboot=numeric(B)
for(i in 1:B){
  indices <- sample(1:n, size = n, replace = TRUE)
  d <- scor[indices, ]
  Sigmaboot <- (n-1)/n * cov(d)
  eigboot <- eigen(Sigmaboot)
  thetaboot[i] <- eigboot$values[1] / sum(eigboot$values)
}
round(c(sample_theta=theta,bias=mean(thetaboot)-theta,sd=sd(thetaboot)),3)


## -----------------------------------------------------------------------------
set.seed(123)
library(DAAG)
data(ironslag)
attach(ironslag)

n <- length(magnetic)

e1 <- e2 <- e3 <- e4 <- numeric(choose(n, 2))
count <- 0

for (i in 1:(n - 1)) {
  for (j in (i + 1):n) {
    
    train_index <- setdiff(1:n, c(i, j))

    x_train <- chemical[train_index]
    y_train <- magnetic[train_index]

    J1 <- lm(y_train ~ x_train)
    yhat_i <- J1$coef[1] + J1$coef[2] * chemical[i]
    yhat_j <- J1$coef[1] + J1$coef[2] * chemical[j]
    e1_i <- magnetic[i] - yhat_i
    e1_j <- magnetic[j] - yhat_j

    J2 <- lm(y_train ~ x_train + I(x_train^2))
    yhat2_i <- J2$coef[1] + J2$coef[2]*chemical[i] + J2$coef[3]*chemical[i]^2
    yhat2_j <- J2$coef[1] + J2$coef[2]*chemical[j] + J2$coef[3]*chemical[j]^2
    e2_i <- magnetic[i] - yhat2_i
    e2_j <- magnetic[j] - yhat2_j

    J3 <- lm(log(y_train) ~ x_train)
    yhat3_i <- exp(J3$coef[1] + J3$coef[2]*chemical[i])
    yhat3_j <- exp(J3$coef[1] + J3$coef[2]*chemical[j])
    e3_i <- magnetic[i] - yhat3_i
    e3_j <- magnetic[j] - yhat3_j

    J4 <- lm(log(y_train) ~ log(x_train))
    yhat4_i <- exp(J4$coef[1] + J4$coef[2]*log(chemical[i]))
    yhat4_j <- exp(J4$coef[1] + J4$coef[2]*log(chemical[j]))
    e4_i <- magnetic[i] - yhat4_i
    e4_j <- magnetic[j] - yhat4_j

    count <- count + 1
    e1[count] <- mean(c(e1_i^2, e1_j^2))
    e2[count] <- mean(c(e2_i^2, e2_j^2))
    e3[count] <- mean(c(e3_i^2, e3_j^2))
    e4[count] <- mean(c(e4_i^2, e4_j^2))
  }
}

LTOCV1 <- mean(e1)
LTOCV2 <- mean(e2)
LTOCV3 <- mean(e3)
LTOCV4 <- mean(e4)

round(c(LTOCV1, LTOCV2, LTOCV3, LTOCV4), 4)


## -----------------------------------------------------------------------------
library(DAAG)
data(ironslag)
attach(ironslag)

n <- length(magnetic)

e1 <- e2 <- e3 <- e4 <- numeric(n)

for (k in 1:n) {

  y <- magnetic[-k]
  x <- chemical[-k]

  J1 <- lm(y ~ x)
  yhat1 <- J1$coef[1] + J1$coef[2] * chemical[k]
  e1[k] <- magnetic[k] - yhat1

  J2 <- lm(y ~ x + I(x^2))
  yhat2 <- J2$coef[1] + J2$coef[2]*chemical[k] + J2$coef[3]*chemical[k]^2
  e2[k] <- magnetic[k] - yhat2

  J3 <- lm(log(y) ~ x)
  logyhat3 <- J3$coef[1] + J3$coef[2]*chemical[k]
  yhat3 <- exp(logyhat3)
  e3[k] <- magnetic[k] - yhat3

  J4 <- lm(log(y) ~ log(x))
  logyhat4 <- J4$coef[1] + J4$coef[2]*log(chemical[k])
  yhat4 <- exp(logyhat4)
  e4[k] <- magnetic[k] - yhat4
}

LOOCV1 <- mean(e1^2)
LOOCV2 <- mean(e2^2)
LOOCV3 <- mean(e3^2)
LOOCV4 <- mean(e4^2)

round(c(LOOCV1, LOOCV2, LOOCV3, LOOCV4), 4)


## -----------------------------------------------------------------------------
set.seed(123)
m=1000
n=100
B=10000
mu=0
sigma=1
ci.norm<-ci.basic<-ci.perc<-matrix(NA,m,2)

for(i in 1:m){
  X=rnorm(n,mu,sigma)
  boot_mean=function(data=X,indices){
    mean(data[indices])
  }
  results=boot(data=X,statistic = boot_mean,R=B)
  ci=boot.ci(results,type=c("norm","basic","perc"))
  ci.norm[i,]<-ci$norm[2:3];ci.basic[i,]<-ci$basic[4:5]
  ci.perc[i,]<-ci$percent[4:5]
}
cat('\nCoverage probabilities:\n')
cat('  norm  =', mean(ci.norm[,1] <= mu & ci.norm[,2] >= mu), '\n')
cat('  basic =', mean(ci.basic[,1] <= mu & ci.basic[,2] >= mu), '\n')
cat('  perc  =', mean(ci.perc[,1] <= mu & ci.perc[,2] >= mu), '\n')

cat('\nLeft miss proportions:\n')
cat('  norm  =', mean(ci.norm[,2] < mu), '\n')
cat('  basic =', mean(ci.basic[,2] < mu), '\n')
cat('  perc  =', mean(ci.perc[,2] < mu), '\n')

cat('\nRight miss proportions:\n')
cat('  norm  =', mean(ci.norm[,1] > mu), '\n')
cat('  basic =', mean(ci.basic[,1] > mu), '\n')
cat('  perc  =', mean(ci.perc[,1] > mu), '\n')



## -----------------------------------------------------------------------------
library(boot)

cramer_von_mises_boot <- function(X, Y, B = 9999, do_plot = TRUE) {
  n1 <- length(X)
  n2 <- length(Y)
  z <- c(X, Y)
  sizes <- c(n1, n2)
  N <- n1 + n2

  Tn <- function(data, indices, sizes) {
    z_perm <- data[indices]    
    n1 <- sizes[1]
    n2 <- sizes[2]
    N <- n1 + n2

    pooled_ranks <- rank(z_perm)

    g1_vals <- z_perm[1:n1]
    g2_vals <- z_perm[(n1 + 1):N]

    ord1 <- order(g1_vals)              
    ord2 <- order(g2_vals)

    r1_sorted <- pooled_ranks[1:n1][ord1] 
    r2_sorted <- pooled_ranks[(n1 + 1):N][ord2] 

    U <- n1 * sum((r1_sorted - seq_len(n1))^2) + 
         n2 * sum((r2_sorted - seq_len(n2))^2)

    W2 <- U / (n1 * n2 * (n1 + n2)) - (4 * n1 * n2 - 1) / (6 * (n1 + n2))
    return(W2)
  }

  boot.obj <- boot::boot(
    data = z,
    statistic = Tn,
    R = B,
    sim = "permutation",
    sizes = sizes
  )

  W2_obs  <- boot.obj$t0
  W2_perm <- as.vector(boot.obj$t)
  p_value <- mean(W2_perm >= W2_obs)

  if (isTRUE(do_plot)) {
    hist(W2_perm, breaks = 30, col = "lightblue",
         main = "Permutation Distribution of W² (boot)",
         xlab = expression(W^2))
    abline(v = W2_obs, col = "red", lwd = 2)
    legend("topright",
           legend = sprintf("Observed W² = %.4f\np = %.4f", W2_obs, p_value),
           bty = "n")
  }

  return(list(W2_obs = W2_obs, p_value = p_value, boot_obj = boot.obj))
}


## -----------------------------------------------------------------------------
set.seed(123)
attach(chickwts)
x <- sort(weight[feed == "soybean"])
y <- sort(weight[feed == "linseed"])
detach(chickwts)
cramer_von_mises_boot(x,y)

## -----------------------------------------------------------------------------
set.seed(123)
count5test <- function(x, y) {
 X <- x- mean(x)
 Y <- y- mean(y)
 outx <- sum(X > max(Y)) + sum(X < min(Y))
 outy <- sum(Y > max(X)) + sum(Y < min(X))
 # return 1 (reject) or 0 (do not reject H0)
 return(as.integer(max(c(outx, outy)) > 5))
 }
n1 <- 20
n2 <- 30
mu1 <- mu2 <- 0
sigma1 <- sigma2 <- 1
m <- 10000
alphahat <- mean(replicate(m, expr={
x <- rnorm(n1, mu1, sigma1)
y <- rnorm(n2, mu2, sigma2)
x <- x- mean(x) #centered by sample mean
y <- y- mean(y)
count5test(x, y)}))
print(alphahat)


## -----------------------------------------------------------------------------
set.seed(123)
count5_stat <- function(X, Y) {
  outx <- sum(X > max(Y)) + sum(X < min(Y))
  outy <- sum(Y > max(X)) + sum(Y < min(X))
  return(max(outx, outy))
}

count5_perm <- function(x, y, B = 9999, alpha = 0.0625) {
  X <- x - mean(x)
  Y <- y - mean(y)
  n1 <- length(X)
  n2 <- length(Y)
  N <- n1 + n2

  pooled_data <- c(X, Y)
  
  T_obs <- count5_stat(X, Y)
  
  perm_stats <- replicate(B, expr = {
    perm_indices <- sample(N, size = n1, replace = FALSE)
    perm_X <- pooled_data[perm_indices]
    perm_Y <- pooled_data[-perm_indices]
    count5_stat(perm_X, perm_Y)
  })
  
  p_value <- mean(perm_stats >= T_obs)
  
  reject <- as.integer(p_value < alpha)

  return(list(
    T_obs = T_obs,
    p_value = p_value,
    reject = reject,
    perm_stats = perm_stats,
    alpha = alpha
  ))
}

n1 <- 20
n2 <- 30
mu1 <- mu2 <- 0
sigma1 <- sigma2 <- 1
m <- 1000 
alpha <- 0.0625

alphahat <- mean(replicate(m, expr = {
  x <- rnorm(n1, mu1, sigma1)
  y <- rnorm(n2, mu2, sigma2)
  count5_perm(x, y, B = 999, alpha = alpha)$reject
}))

cat(sprintf(" Error I：%.4f(α=%.2f)\n", alphahat, alpha))

## -----------------------------------------------------------------------------
logistic=function(N,b1,b2,b3,f0){
  X1=rpois(N,1)
  X2=rexp(N,1)
  X3=rbinom(N,1,0.5)
  
  g=function(z){
    tmp<-exp(-z-b1*X1-b2*X2-b3*X3); p<-1/(1+tmp)
    mean(p)-f0
  }
  
  root=uniroot(g,c(-20,1))
  return(alpha=root$root)
}

## -----------------------------------------------------------------------------
N=1000
b1=1
b2=1
b3=-1
f0=0.1
  X1=rpois(N,1)
  X2=rexp(N,1)
  X3=rbinom(N,1,0.5)
  
  g=function(z){
    tmp<-exp(-z-b1*X1-b2*X2-b3*X3); p<-1/(1+tmp)
    mean(p)-f0
  }
  g_vec <- Vectorize(g)
  curve(g_vec,-20,1)
  

## -----------------------------------------------------------------------------
set.seed(123)
N=1e6
b1=1
b2=1
b3=-1
f0=c(0.1,0.01,0.001,0.0001)
alpha=numeric(length(f0))
for(i in 1:length(f0)){
  alpha[i]=logistic(N,b1,b2,b3,f0[i])
}
print(alpha)

## -----------------------------------------------------------------------------
plot(
  x=alpha,
  y=-log(f0),
  main="alpha vs -logf0",
  xlab="alpha",
  ylab="-logf0"
)

lm_fit=lm(-log(f0)~alpha)
abline(
  lm_fit,   
  col = "red", 
  lwd = 2,    
  lty = 1         
)


## -----------------------------------------------------------------------------
set.seed(123)

sd <- c(1, 2, 4)
B <- 4000
chains <- list()

for (i in 1:length(sd)) {
  Xt <- numeric(B + 1)
  Xt[1] <- 0
  accept <- 0 
  
  for (j in 1:B) {
    Y <- rnorm(1, Xt[j], sd[i])
    U <- runif(1)
    beta <- exp(-abs(Y) + abs(Xt[j]))
    
    if (U <= beta) {
      Xt[j + 1] <- Y
      accept <- accept + 1
    } else {
      Xt[j + 1] <- Xt[j]
    }
  }
  
  chains[[i]] <- Xt

  cat("Proposal SD =", sd[i], 
      "Acceptance rate =", round(accept / B, 3), "\n")
}

colors <- c("red", "blue", "forestgreen")
plot(NULL, type = "n", xlim = c(0, B), ylim = range(unlist(chains)),
     xlab = "Iteration", ylab = "X", main = "Random Walk Metropolis Chains")

for (i in 1:length(sd)) {
  lines(chains[[i]], col = colors[i], lwd = 1.2)
}

legend("topright", legend = paste("SD =", sd),
       col = colors, lwd = 2, bty = "n")


## -----------------------------------------------------------------------------
gelman_rubin <- function(chains, max_iter = NULL) {
  m <- length(chains)
  n <- length(chains[[1]])
  
  if (!is.null(max_iter)) {
    n <- max_iter
    chains <- lapply(chains, function(x) x[1:n])
  }

  means <- sapply(chains, mean)
  overall_mean <- mean(means)

  B <- n * var(means)

  W <- mean(sapply(chains, var))

  V_hat <- ((n - 1) / n) * W + (1 / n) * B
  
  R_hat <- sqrt(V_hat / W)
  return(R_hat)
}

steps <- seq(100, B + 1, by = 20)   
R_vals <- numeric(length(steps))

for (k in 1:length(steps)) {
  R_vals[k] <- gelman_rubin(chains, max_iter = steps[k])
}

plot(steps, R_vals, type = "l", lwd = 1, col = "blue",
     xlab = "Number of samples", ylab = expression(hat(R)),
     main = "Gelman-Rubin Statistic (Manual Calculation)")


abline(h = 1.2, col = "red", lwd = 2, lty = 2)
text(x = max(steps)*0.9, y = 1.22, labels = "Threshold = 1.2", col = "red", pos = 3)
abline(h = 1, col = "red", lty = 3)



## -----------------------------------------------------------------------------
set.seed(123)
B <- 10000
n <- 10
a <- 2
b <- 4
n_chains <- 3

chains_X <- list()
chains_Y <- list()
Y1 <- c(0.2, 0.5, 0.8) 

for (m in 1:n_chains) {
  X <- numeric(B)
  Y <- numeric(B + 1)
  Y[1] <- Y1[m]
  
  for (i in 1:B) {
    X[i] <- rbinom(1, n, Y[i])
    Y[i + 1] <- rbeta(1, a + X[i], n - X[i] + b)
  }
  
  chains_X[[m]] <- X
  chains_Y[[m]] <- Y[-1]
}

library(scatterplot3d)

cols <- c("red", "blue", "forestgreen")
scatterplot3d(
  x = unlist(chains_X),
  y = unlist(chains_Y),
  z = rep(1:n_chains, each = B),
  color = rep(cols, each = B),
  pch = 16, cex.symbols = 0.4,
  xlab = "X", ylab = "Y", zlab = "Chain Index",
  main = "3D Visualization of Gibbs Chains"
)
legend("topright", legend = paste("Chain", 1:3), col = cols, pch = 16, bty = "n")



## -----------------------------------------------------------------------------
gelman_rubin <- function(chains, max_iter = NULL) {
  m <- length(chains)
  n <- length(chains[[1]])
  
  if (!is.null(max_iter)) {
    max_iter <- min(max_iter, n)
    chains <- lapply(chains, \(x) x[1:max_iter])
    n <- max_iter
  }
  
  chain_means <- sapply(chains, mean)
  overall_mean <- mean(chain_means)
  
  B <- n * var(chain_means)
  W <- mean(sapply(chains, var))
  
  V_hat <- ((n - 1)/n) * W + (1/n) * B
  sqrt(V_hat / W)
}

steps <- seq(100, B, by = 20)
R_x <- sapply(steps, \(k) gelman_rubin(lapply(chains_X, \(x) x[1:k])))
R_y <- sapply(steps, \(k) gelman_rubin(lapply(chains_Y, \(y) y[1:k])))

par(mfrow = c(2, 1), mar = c(4, 4, 2, 1))

plot(steps, R_x, type = "l", lwd = 2, col = "steelblue",
     xlab = "Samples per Chain", ylab = expression(hat(R)),
     main = "Gelman-Rubin: Mean of X", ylim = c(0.95, 1.3))
abline(h = c(1, 1.2), col = "red", lty = c(2, 3), lwd = 1.5)
text(max(steps)*0.8, 1.03, "hat(R) = 1", col = "red", cex = 0.8)
text(max(steps)*0.8, 1.23, "Threshold = 1.2", col = "red", cex = 0.8)
grid(col = "gray80", lty = 1, lwd = 0.5)

plot(steps, R_y, type = "l", lwd = 2, col = "darkgreen",
     xlab = "Samples per Chain", ylab = expression(hat(R)),
     main = "Gelman-Rubin: Mean of Y", ylim = c(0.95, 1.3))
abline(h = c(1, 1.2), col = "red", lty = c(2, 3), lwd = 1.5)
text(max(steps)*0.8, 1.03, "hat(R) = 1", col = "red", cex = 0.8)
text(max(steps)*0.8, 1.23, "Threshold = 1.2", col = "red", cex = 0.8)
grid(col = "gray80", lty = 1, lwd = 0.5)

cat("\nFinal Results (", B, " samples):\n", sep = "")
cat("Mean X (chains 1-3):", round(sapply(chains_X, mean), 4), "\n")
cat("Mean Y (chains 1-3):", round(sapply(chains_Y, mean), 4), "\n")
cat("Final R-hat (X):", round(tail(R_x, 1), 4), "\n")
cat("Final R-hat (Y):", round(tail(R_y, 1), 4), "\n")

## -----------------------------------------------------------------------------
intervals <- matrix(c(
  11, 12,
  8, 9,
    27, 28,
  13, 14,
  16, 17,
  0, 1,
  23, 24,
  10, 11,
  24, 25,
  2, 3
), ncol = 2, byrow = TRUE)
u <- intervals[, 1]
v <- intervals[, 2]


EX_i <- function(lam, u, v) {
  A <- exp(-lam * u)
  B <- exp(-lam * v)
  D <- A - B
  num <- (u + 1/lam) * A - (v + 1/lam) * B
  return(num / D)
}


g_fun <- function(lam, u, v) {
  S <- sum(EX_i(lam, u, v))
  return(length(u) / S)
}


EM <- function(lam0, u, v, tol=1e-12, max_iter=5000) {
  lam <- lam0
  history <- c(lam)
  for (k in 1:max_iter) {
    lam_new <- g_fun(lam, u, v)
    history <- c(history, lam_new)
    if (abs(lam_new - lam) < tol) break
    lam <- lam_new
  }
  return(list(estimate=lam, history=history))
}


g_prime_numeric <- function(lam, u, v, eps=1e-8) {
  (g_fun(lam + eps, u, v) - g_fun(lam - eps, u, v)) / (2 * eps)
}

nr_fp <- function(initial_lam, u, v, tol=1e-12, max_iter=1000) {
  lam <- initial_lam
  history <- c(lam)
  
  for (k in 1:max_iter) {
    gval <- g_fun(lam, u, v)
    h <- gval - lam
    gprime <- g_prime_numeric(lam, u, v)
    hprime <- gprime - 1
    
    if (abs(hprime) < 1e-14) stop("h' too small, stopping to avoid instability")
    
    lam_new <- lam - h / hprime
    history <- c(history, lam_new)
    
    if (abs(lam_new - lam) < tol) break
    if (!is.finite(lam_new) || lam_new <= 0) stop("Newton diverged or hit invalid point")
    
    lam <- lam_new
  }
  
  return(list(estimate=lam, history=history))
}

lam0 = 0.1

em_res <- EM(lam0, u, v)
nr_res <- nr_fp(lam0, u, v)

lambda_hat_em <- em_res$estimate
lambda_hat_nr <- nr_res$estimate

cat("EM estimate =", lambda_hat_em, "\n")
cat("Newton fixed point estimate =", lambda_hat_nr, "\n\n")

gprime_star <- g_prime_numeric(lambda_hat_em, u, v)
cat("g'(lambda*) =", gprime_star, "\n")
cat("Since |g'(lambda*)| < 1, EM converges linearly.\n")


plot(em_res$history, type='o', pch=19, col='blue',
     main="EM Algorithm: Convergence Trajectory", 
     ylab="Estimated λ", xlab="Iteration")
abline(h=lambda_hat_em, col='red', lty=2)

errors_em <- abs(em_res$history - lambda_hat_em)
plot(errors_em, type='o', pch=19, col='blue', log='y',
     main="EM Algorithm: Error Decay", 
     ylab="|λ_k - λ*| (log scale)", xlab="Iteration")

plot(nr_res$history, type='o', pch=19, col='green',
     main="Newton's Method: Convergence Trajectory", 
     ylab="Estimated λ", xlab="Iteration")
abline(h=lambda_hat_nr, col='red', lty=2)

errors_nr <- abs(nr_res$history - lambda_hat_nr)
plot(errors_nr, type='o', pch=19, col='green', log='y',
     main="Newton's Method: Error Decay", 
     ylab="|λ_k - λ*| (log scale)", xlab="Iteration")



cat("\n--- Convergence Comparison ---\n")
cat("EM iterations =", length(em_res$history)-1, "\n")
cat("Newton iterations =", length(nr_res$history)-1, "\n")

## -----------------------------------------------------------------------------
set.seed(123)
xs <- list(runif(10), runif(5))
 ws <- list(rpois(10, 2) + 1, rpois(5, 2) + 1)
 my.weighted.mean <- function(i)
 weighted.mean(xs[[i]], ws[[i]])
 unlist(lapply(seq_along(xs), my.weighted.mean))

## -----------------------------------------------------------------------------
set.seed(123)

xs <- list(runif(10), runif(5))
ws <- list(rpois(10, 2) + 1, rpois(5, 2) + 1)

wm <- function(x, w) {
  weighted.mean(x, w)
}

my_mapply_vapply <- function(FUN, ..., FUN.VALUE, MoreArgs = NULL) {
  
  mapped <- Map(
    function(...) {
      do.call(FUN, c(list(...), MoreArgs))
    },
    ...
  )
  
  vapply(mapped, identity, FUN.VALUE = FUN.VALUE)
}

result <- my_mapply_vapply(
  wm,    
  xs, ws,     
  FUN.VALUE = numeric(1)   
)
print(result)


## -----------------------------------------------------------------------------
fast_chisq <- function(x, y) {
  tbl <- table(x, y)
  row_tot  <- rowSums(tbl)
  col_tot  <- colSums(tbl)
  total    <- sum(tbl)

  expected <- outer(row_tot, col_tot) / total
  X2 <- sum((tbl - expected)^2 / expected)
  df <- (nrow(tbl) - 1) * (ncol(tbl) - 1)
  pval <- pchisq(X2, df = df, lower.tail = FALSE)

  list(statistic = X2, df = df, p.value = pval)
}

## -----------------------------------------------------------------------------
x <- sample(c("A", "B", "C"), size = 200, replace = TRUE)
y <- sample(c("Yes", "No"), size = 200, replace = TRUE)
x_int <- as.integer(factor(x))
y_int <- as.integer(factor(y))
fast_chisq(x_int, y_int)

## -----------------------------------------------------------------------------
fast_table2_simple <- function(x, y) {
  n <- length(x)
  if (n == 0L) {
    return(matrix(integer(0), nrow = 0, ncol = 0))
  }

  xmin <- min(x); xmax <- max(x)
  ymin <- min(y); ymax <- max(y)

  nx <- as.integer(xmax - xmin + 1L)
  ny <- as.integer(ymax - ymin + 1L)
  idx <- (x - xmin) * ny + (y - ymin) + 1L

  counts <- tabulate(idx, nbins = nx * ny)
  mat <- matrix(counts, nrow = nx, ncol = ny, byrow = TRUE,
                dimnames = list(as.character(xmin:xmax),
                                as.character(ymin:ymax)))
  mat
}


## -----------------------------------------------------------------------------
fast_chisq <- function(x, y) {
  tbl <- fast_table2_simple(x, y)
  row_tot  <- rowSums(tbl)
  col_tot  <- colSums(tbl)
  total    <- sum(tbl)

  expected <- outer(row_tot, col_tot) / total
  X2 <- sum((tbl - expected)^2 / expected)
  df <- (nrow(tbl) - 1) * (ncol(tbl) - 1)
  pval <- pchisq(X2, df = df, lower.tail = FALSE)

  list(statistic = X2, df = df, p.value = pval)
}

x <- sample(c("A", "B", "C"), size = 200, replace = TRUE)
y <- sample(c("Yes", "No"), size = 200, replace = TRUE)
x_int <- as.integer(factor(x))
y_int <- as.integer(factor(y))

fast_chisq(x_int, y_int)

## -----------------------------------------------------------------------------
library(Rcpp)

cppFunction('
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
NumericVector mh_theta_cpp(int n_iter = 50000,
                           double theta_init = 0.5,
                           double proposal_sd = 0.05) {

    // Observed counts
    int n1 = 125, n2 = 18, n3 = 20, n4 = 34;

    NumericVector out(n_iter);
    double theta = theta_init;

    // log-likelihood
    auto loglik = [&](double th)->double{
        if (th <= 0.0 || th >= 1.0) return R_NegInf;

        double p1 = 0.5 + th/4.0;
        double p2 = (1.0 - th)/4.0;
        double p3 = p2;
        double p4 = th/4.0;

        return n1*std::log(p1) + 
               n2*std::log(p2) + 
               n3*std::log(p3) + 
               n4*std::log(p4);
    };

    double loglik_now = loglik(theta);

    for (int i = 0; i < n_iter; ++i) {

        double prop = R::rnorm(theta, proposal_sd);
        double loglik_prop = loglik(prop);

        double log_acc = loglik_prop - loglik_now;

        if (std::log(R::runif(0.0, 1.0)) < log_acc) {
            theta = prop;
            loglik_now = loglik_prop;
        }

        out[i] = theta;
    }

    return out;
}
')


set.seed(123)
samps <- mh_theta_cpp(20000)
plot(samps, type="l")
hist(samps, breaks=40)


## -----------------------------------------------------------------------------
mh_theta_R <- function(n_iter = 50000, theta_init = 0.5, proposal_sd = 0.05) {
  n1 <- 125; n2 <- 18; n3 <- 20; n4 <- 34
  out <- numeric(n_iter)
  theta <- theta_init

  loglik <- function(th){
    if(th <= 0 || th >= 1) return(-Inf)
    p1 <- 0.5 + th/4
    p2 <- (1-th)/4
    p3 <- (1-th)/4
    p4 <- th/4
    n1*log(p1) + n2*log(p2) + n3*log(p3) + n4*log(p4)
  }

  loglik_now <- loglik(theta)

  for(i in 1:n_iter){
    prop <- rnorm(1, theta, proposal_sd)
    loglik_prop <- loglik(prop)

    if (log(runif(1)) < (loglik_prop - loglik_now)){
      theta <- prop
      loglik_now <- loglik_prop
    }
    out[i] <- theta
  }
  out
}

set.seed(123)
samps <- mh_theta_R(20000)
plot(samps, type="l")
hist(samps, breaks=40)

## -----------------------------------------------------------------------------
set.seed(123)
post_cpp <- mh_theta_cpp()
post_R   <- mh_theta_R()

## -----------------------------------------------------------------------------
qqplot(post_R, post_cpp,
       main = "QQ Plot: R vs Rcpp MH Posterior Samples",
       xlab = "R", ylab = "Rcpp")
abline(0, 1, col = 2)

## -----------------------------------------------------------------------------
library(microbenchmark)

microbenchmark(
  R_version   = mh_theta_R(20000),
  Rcpp_version = mh_theta_cpp(20000),
  times = 20
)

