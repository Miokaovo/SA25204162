## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(echo = TRUE, message = FALSE, warning = FALSE,
                      fig.width = 7, fig.height = 5)

## -----------------------------------------------------------------------------
d1 <- c(-2.961, 0.478, -0.391, -0.869, -0.460,
        -0.937, 0.779, -1.409, 0.027, -1.569)
d2 <- c(1.608, 1.009, 0.878, 1.600, -0.263, 0.680,
        2.280, 2.390, 1.793, 8.091, 1.468)

n1 <- length(d1)
n2 <- length(d2)

D_obs <- mean(d1) - mean(d2)
se_samp <- sqrt(var(d1)/n1 + var(d2)/n2)

## -----------------------------------------------------------------------------
set.seed(100)
B <- 10000
D_star <- numeric(B)

for (b in 1:B) {
  x1_star <- sample(d1, n1, replace = TRUE)
  x2_star <- sample(d2, n2, replace = TRUE)
  D_star[b] <- mean(x1_star) - mean(x2_star)
}
se_boot <- sd(D_star)

## -----------------------------------------------------------------------------
cat("原始样本算得的 D:", round(D_obs, 4), "\n")
cat("原始样本标准误估计:", round(se_samp, 4), "\n")
cat("自助法标准误:", round(se_boot, 4), "\n")

## -----------------------------------------------------------------------------
knitr::kable(iris[1:6, ], booktabs = TRUE)

## -----------------------------------------------------------------------------
set.seed(1)
n<-1000
u<-runif(n) #均匀分布样本
x<-ifelse(u<0.5,log(2*u),-log(2*(1-u))) #逆变换
hist(x,prob=TRUE,breaks=100,main="逆变换法生成的拉普拉斯分布样本(n=1000)",xlab="x",ylab ="密度",ylim=c(0, 0.55)) #直方图
curve(0.5*exp(-abs(x)),add = TRUE) #理论值曲线

## -----------------------------------------------------------------------------
set.seed(1)
n<-1000
u<-runif(n) #均匀分布样本
for(i in 1:n){
  if (u[i]<=0.1){
    x[i]<-0
  }
  else if (u[i]<=0.3){
    x[i]<-1
  }
  else if (u[i]<=0.5){
    x[i]<-2
  }
  else if (u[i]<=0.7){
    x[i]<-3
  }
  else{
    x[i]<-4
  }
} #逆变换
freq_x<-table(x)/n #频率
print(freq_x)
x1<-sample(x=c(0,1,2,3,4),size=n,replace=TRUE,prob=c(0.1,0.2,0.2,0.2,0.3)) #sample
freq_x1<-table(x1)/n
print(freq_x1)

## -----------------------------------------------------------------------------
rbeta_AR<-function(n,a,b){
  x_mode<-(a-1)/(a+b-2)
  c<-dbeta(x_mode,a,b) #计算上界c
  x<-numeric(n)
  k<-0 #已接受的样本数
  j<-0 #迭代次数
  while (k<n){
    j<-j+1
    u <- runif(1) #用于接受、拒绝
    y <- runif(1) #分布g采样
    if (u<=dbeta(y,a,b)/c){
      k<-k+1
      x[k]<-y
    }
  }
  list(sample=x,totaltime=j)
}

## -----------------------------------------------------------------------------
set.seed(1)
n<-1000
x<-rbeta_AR(n,a=3,b=2)
x1<-x$sample
cat("总迭代次数:",x$totaltime, "\n")
cat("平均接受次数 (理论值 c =", 16/9, "):",x$totaltime/n)
hist(x1,prob=TRUE,breaks=30,main="Acceptance-Rejection:Beta(3,2) Sample(n=1000)",xlab="x",ylab="Density",ylim=c(0,3)) #直方图
curve(dbeta(x, 3, 2),add = TRUE) #理论值曲线

## -----------------------------------------------------------------------------
rnorm_mix<-function(n,p1){ #生成混合样本
  b<-sample(0:1,size=n,replace=TRUE,prob=c(p1,1-p1))
  x<-ifelse(b==0,rnorm(n,mean=0,sd=1),rnorm(n,mean=3,sd=1))
  x
}
dmix<-function(x,p1){  #混合密度
  p1*dnorm(x,0,1)+(1-p1)*dnorm(x,3,1)
}

## -----------------------------------------------------------------------------
set.seed(1)
n<-1000
x<-rnorm_mix(n,p1=0.75)
hist(x,prob=TRUE,breaks=30,main="Normal Location Mixture (p1=0.75,n=1000)",xlab="x",ylab="Density",ylim=c(0,0.5))
curve(dmix(x,p1=0.75),add=TRUE)

## -----------------------------------------------------------------------------
par(mfrow=c(3,3))
p1_all <- c(0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9)
for(p1 in p1_all){
  x<-rnorm_mix(n,p1=p1)
  hist(x,prob = TRUE, breaks=50,main=paste0("p1=",p1),xlab="x",ylab="Density",ylim = c(0, 0.5))
    curve(dmix(x, p1 = p1),col="red",add=TRUE,lwd = 2)
}

## -----------------------------------------------------------------------------
set.seed(1)
n<-1000
r<-4
beta<-2
lambda<-rgamma(n,shape=r,rate=beta) #得到lambda
y<-rexp(n,rate=lambda) #以lambda为速率采样
hist(y,prob=TRUE,breaks=50,main = "Exponential-Gamma Mixture",xlab="y",ylab="Density",xlim=c(0,8))

## -----------------------------------------------------------------------------
set.seed(100)
MC_beta<-function(x, m=10000){
  u<-runif(m)
  mean(u<=x)   #计算cdf的蒙特卡洛估计
}
x<-seq(0.1,0.9,by = 0.1)
e<-sapply(x, MC_beta,m=10000)
v_true<-pbeta(x,3,3)
result<-data.frame(
  x_res=x,
  MC=e,
  pbeta=v_true,    #理论cdf值
  diff=e-v_true
)
print(round(result,5))

## -----------------------------------------------------------------------------
set.seed(100)
m<-10000
U<-runif(m)
T1<-exp(U)
T2<-(exp(U)+exp(1-U))/2
var(T1)   #单个e^U的样本方差
var(T2)   #单个对偶对平均的样本方差
var(T2)/var(T1)   #单个变量方差比
var_mc<-var(T1)/m   #简单MC估计量的方差
var_anti<-var(T2)/(m/2)   #对偶变量估计量的方差
var_anti/var_mc    #估计量方差比

## -----------------------------------------------------------------------------
set.seed(100)
g<-function(x){      #截断正态分布的概率密度函数
  x^2/sqrt(2*pi)*exp(-x^2/2)
}
f1<-function(x){
  dnorm(x)/(1-pnorm(1))
}
r_f1<-function(n){    #逆变换法生成样本
  u<-runif(n)
  qnorm(pnorm(1)+u*(1-pnorm(1)))
}
f2<-function(x){   #平移指数分布的概率密度函数
  exp(-(x-1))
}
r_f2<-function(n){
  u<-runif(n)
  1-log(1-u)
}
m<-10000
x1<-r_f1(m)
w1<-g(x1)/f1(x1)
est1<-mean(w1)  #用均值估计积分
se1<-sd(w1)/sqrt(m)

x2<-r_f2(m)
w2<-g(x2)/f2(x2)
est2<-mean(w2)
se2<-sd(w2)/sqrt(m)
true_val<-integrate(g, 1, Inf)$value #积分的真实值

cat("真实值=",true_val,"\n")
cat("截断正态估计=", est1,"se=",se1,"\n")
cat("平移指数估计=", est2,"se=",se2)

## -----------------------------------------------------------------------------
set.seed(100)
g<-function(x){
  exp(-x)/(1+x^2)
}
f3<-function(x){
  exp(-x)/(1-exp(-1))
}
qf3 <- function(u){    #f3的CDF的逆
  -log(1-u*(1-exp(-1)))
}
m<-10000
k<-5
m_j<-m/k
breaks<-qf3(seq(0,1,length.out=k+1))   #f3的0%,20%,40%,60%,80%,100%分位点
theta_all<-numeric(k)   #用来保存5个子区间各自的积分估计值

for (j in 1:k){
  a<-breaks[j]
  b<-breaks[j+1]   #第j个子区间的左右端点
  u<-runif(m_j)
  x<--log(exp(-a)-u*(exp(-a)-exp(-b)))
  theta_all[j]<-mean(g(x)/(k*f3(x)))
}
theta_hat_all<-sum(theta_all)
cat("分层重要性抽样估计=",theta_hat_all,"\n")
cat("真实值（数值积分）=",integrate(g,0,1)$value)

## -----------------------------------------------------------------------------
set.seed(100)
n_values<-c(1e4,2e4,4e4,6e4,8e4)
repeats<-100
a_n<-numeric(length(n_values)) #每个 n 对应的平均计算时间
for(i in seq_along(n_values)){
  n<-n_values[i]
  times<-numeric(repeats)
  for(r in 1:repeats){
    x<-sample(1:n)  #生成1:n的随机排列
    times[r]<-system.time(
      sort(x,method="quick")
    )[["elapsed"]]
  }
  a_n[i]<-mean(times)   #计算平均时间
}
t_n<-n_values*log(n_values)
fit<-lm(a_n~t_n)
summary(fit)
plot(t_n,a_n,xlab=expression(t[n]==n*log(n)),ylab=expression(a[n]),main="随机快速排序平均时间&nlogn")
abline(fit,col="red")

## -----------------------------------------------------------------------------
set.seed(100)
mu0<-500
sigma<-100
m<-1000
alpha<-0.05
mu_all<-seq(450, 650, 10)  #备择均值从450到650
s<-c(10,20,30,40,50)
power.mat<-matrix(0,nrow=length(mu_all),ncol=length(s)) #矩阵用来存储功效

for(k in 1:length(s)){
  n<-s[k]
  for(i in 1:length(mu_all)){
    mu1<-mu_all[i]
    pvalues<-replicate(m,{
      x<-rnorm(n,mean=mu1,sd=sigma)
      t.test(x,alternative="greater",mu=mu0)$p.value
    })
    power.mat[i,k]<-mean(pvalues<=alpha)
  }
}
plot(mu_all,power.mat[,1],type="l",lty=1,ylim=c(0,1),
     xlab=expression(mu),ylab="Power",
     main="Power curves for different sample sizes")
lines(mu_all,power.mat[,2],lty=2)
lines(mu_all,power.mat[,3],lty=3)
lines(mu_all,power.mat[,4],lty=4)
lines(mu_all,power.mat[,5],lty=5)
abline(h=alpha,lty=6)
legend("bottomright",legend=paste("n=",s),lty=1:5,bty="n")

## -----------------------------------------------------------------------------
set.seed(100)
n<-20
alpha<-0.05
m<-10000
mu<-2
cv<-replicate(m,{
  x<-rchisq(n,df=2)
  ci<-t.test(x,conf.level=0.95)$conf.int
  (ci[1]<=mu)&&(mu<=ci[2])
})
p.hat<-mean(cv)
se.hat<-sqrt(p.hat*(1-p.hat)/m)
c(p.hat=p.hat,se.hat=se.hat)

## -----------------------------------------------------------------------------
set.seed(100)
m<-10000 
n<-c(10,30,100,300) #大小样本对于正态近似程度不同
alpha<-0.05
res<-matrix(0,nrow=length(n),ncol=3)
colnames(res)<-c("chi2","unif","exp")
rownames(res)<-paste("n =",n)
f<-function(g,mu0,n,m){ #g是生成样本的函数
  r<-replicate(m,{
    x<-g(n)   #生成样本
    t.test(x,mu=mu0,alternative="two.sided")$p.value<=alpha  #双侧t检验
  })
  mean(r)
}
for (i in 1:length(n)){
  res[i,1]<-f(function(ni) rchisq(ni,1),1,n[i],m)
  res[i,2]<-f(function(ni) runif(ni,0,2),1,n[i],m)
  res[i,3]<-f(function(ni) rexp(ni,1),1,n[i],m)
}
round(res,4)

## -----------------------------------------------------------------------------
set.seed(42)
n <- 100
alpha_true <- 1.0
beta_true <- 0.5
gamma_true <- 2.0

X <- rnorm(n)
Z <- rnorm(n)
epsilon <- rnorm(n)

# 生成 Y
Y <- alpha_true + beta_true * X + gamma_true * Z + epsilon

# ==========================================
# 2. 置换检验 (Permutation Test)
# ==========================================
permutation_test_beta_R <- function(X, Z, Y, B = 5000) {
  
  # 步骤 1: 计算原始统计量
  # 拟合原模型
  model_orig <- lm(Y ~ X + Z)
  # 提取 X 的系数 (对应变量名为 "X")
  beta_obs <- coef(model_orig)["X"]
  T_obs <- abs(beta_obs)
  
  # 步骤 2 & 3: 循环置换
  # 初始化一个长度为 B 的向量来存储每次置换的统计量 (比在循环里用 count++ 更快)
  T_perms <- numeric(B)
  
  for (b in 1:B) {
    # 打乱 Y
    Y_perm <- sample(Y)
    
    # 重新拟合模型
    model_perm <- lm(Y_perm ~ X + Z)
    beta_perm <- coef(model_perm)["X"]
    
    # 存储绝对值
    T_perms[b] <- abs(beta_perm)
  }
  
  # 步骤 4: 计算 p 值
  # 计算有多少次置换的统计量大于等于原始统计量
  count <- sum(T_perms >= T_obs)
  p_value <- count / B
  
  return(list(beta_obs = beta_obs, p_value = p_value))
}

# 运行置换检验
result <- permutation_test_beta_R(X, Z, Y, B = 5000)

# 打印结果
cat(sprintf("原始数据估计的 beta 值: %.4f\n", result$beta_obs))
cat(sprintf("置换检验得到的 p 值: %.4f\n", result$p_value))
if(result$p_value < 0.05) {
  cat("在显著性水平 α=0.05 下, 拒绝原假设 H0 (beta=0)\n")
} else {
  cat("在显著性水平 α=0.05 下, 不能拒绝原假设 H0 (beta=0)\n")
}

## -----------------------------------------------------------------------------
set.seed(100)
N<-1000    #假设检验个数
m0<-950      #原假设成立的个数
m1<-50     #备择假设成立的个数
m<-10000  #实验次数
alpha<-0.1

V<-matrix(0,m,2)    #错误拒绝的原假设个数
R<-matrix(0,m,2)  #总拒绝个数
S<-matrix(0,m,2)   #正确拒绝的备择假设个数

for(b in 1:m){
  pval<-c(runif(m0),rbeta(m1,0.1,1))   #原假设U(0,1)，备择假设Beta(0.1,1)
  alt<-rep(c(FALSE,TRUE),c(m0,m1))   #TRUE表示备择假设

  #Bonferroni校正
  rej.b<-pval<=alpha/N

  #B-H校正p值
  o<-order(pval)
  adj<-pmin(1,pval[o]*N/(1:N))
  adj<-rev(cummin(rev(adj)))
  rej.h<-logical(N)
  rej.h[o]<-adj<=alpha

  for(k in 1:2){     #k=1是Bonferroni，k=2是B-H
    rej<-if(k==1) rej.b else rej.h
    V[b,k]<-sum(rej&!alt)
    R[b,k]<-sum(rej)
    S[b,k]<-sum(rej&alt)
  }
}

#把FWER、FDR、TPR组成表格
tab<-rbind(FWER=colMeans(V>0),FDR=colMeans(V/pmax(R,1)),TPR=colMeans(S/m1))
colnames(tab)<-c("Bonferroni","B-H")
round(tab,4)

#平均拒绝个数
colMeans(R)

## -----------------------------------------------------------------------------
library(boot)
set.seed(100)
lam<-1
m<-1000
B<-999
stat<-function(x,i) 1/mean(x[i])   #lambda的极大似然估计

res<-NULL
for(n in c(20,50)){   #两种样本量
  bias.b<-se.b<-bias.j<-se.j<-numeric(m)
  cov<-matrix(FALSE,m,4)
  est<-numeric(m)

  for(r in 1:m){
    x<-rexp(n,rate=lam)   #生成指数样本
    est[r]<-1/mean(x)   #样本估计值
    obj<-boot(x,stat,R=B)

    #自助法
    bias.b[r]<-mean(obj$t)-obj$t0
    se.b[r]<-sd(obj$t)

    #刀切法
    thj<-numeric(n)
    for(i in 1:n) thj[i]<-1/mean(x[-i])   #第i个刀切估计
    bias.j[r]<-(n-1)*(mean(thj)-obj$t0)
    se.j[r]<-sqrt((n-1)*mean((thj-obj$t0)^2))

    #四种95%区间
    ci<-suppressWarnings(boot.ci(obj,type=c("norm","basic","perc","bca")))
    cov[r,]<-c(ci$norm[2]<=lam&&lam<=ci$norm[3],
               ci$basic[4]<=lam&&lam<=ci$basic[5],
               ci$perc[4]<=lam&&lam<=ci$perc[5],
               ci$bca[4]<=lam&&lam<=ci$bca[5])
  }

  #汇总偏差、标准误和四种区间的覆盖率
  res<-rbind(res,data.frame(n=n,bias.true=lam/(n-1),bias.boot=mean(bias.b),
                            bias.jack=mean(bias.j),se.true=sd(est),
                            se.boot=mean(se.b),se.jack=mean(se.j),
                            cov.norm=mean(cov[,1]),cov.basic=mean(cov[,2]),
                            cov.perc=mean(cov[,3]),cov.bca=mean(cov[,4])))
}
round(res,4)

## -----------------------------------------------------------------------------
library(boot)
library(bootstrap)
data(scor)
set.seed(100)
theta<-function(x){   #第一主成分的方差贡献率
  n<-nrow(x)
  S<-cov(x)*(n-1)/n   #协方差矩阵的MLE
  ev<-eigen(S,symmetric=TRUE,only.values=TRUE)$values
  ev[1]/sum(ev)
}
stat<-function(x,i) theta(x[i,])   #自助法用的统计量
obj<-boot(scor,stat,R=2000)   #自助抽样2000次
#偏差和标准误
c(theta.hat=obj$t0,bias=mean(obj$t)-obj$t0,se=sd(obj$t))
boot.ci(obj,type="perc")   #百分位置信区间

## -----------------------------------------------------------------------------
library(bootstrap)
data(scor)

theta<-function(x){   #第一主成分的方差贡献率
  n<-nrow(x)
  S<-cov(x)*(n-1)/n   #协方差矩阵的MLE
  ev<-eigen(S,symmetric=TRUE,only.values=TRUE)$values
  ev[1]/sum(ev)
}

n<-nrow(scor)
th<-theta(scor)
thj<-sapply(1:n,function(k) theta(scor[-k,]))   #删掉第k个观测后的估计

bias.j<-(n-1)*(mean(thj)-th)   #刀切偏差
se.j<-sqrt((n-1)*mean((thj-th)^2))   #刀切标准误
c(theta=th,bias.jack=bias.j,se.jack=se.j)
range(thj)

## -----------------------------------------------------------------------------
library(DAAG)
data(ironslag)
d<-ironslag
n<-nrow(d)
pairs<-t(combn(n,2))   #所有留出两个观测的组合

e<-matrix(NA,nrow(pairs),4)
colnames(e)<-c("L1","L2","L3","L4")

for(r in 1:nrow(pairs)){   #每种留法做一次
  te<-pairs[r,]
  tr<-setdiff(1:n,te)   #剩下的观测用来拟合
  y<-d$magnetic[tr]
  x<-d$chemical[tr]

  #四个模型
  f1<-lm(y~x)
  f2<-lm(y~x+I(x^2))
  f3<-lm(log(y)~x)
  f4<-lm(log(y)~log(x))

  #留出点的预测值
  p1<-f1$coef[1]+f1$coef[2]*d$chemical[te]
  p2<-f2$coef[1]+f2$coef[2]*d$chemical[te]+f2$coef[3]*d$chemical[te]^2
  p3<-exp(f3$coef[1]+f3$coef[2]*d$chemical[te])
  p4<-exp(f4$coef[1]+f4$coef[2]*log(d$chemical[te]))

  #两个留出点的平均平方预测误差
  e[r,]<-c(mean((d$magnetic[te]-p1)^2),mean((d$magnetic[te]-p2)^2),
           mean((d$magnetic[te]-p3)^2),mean((d$magnetic[te]-p4)^2))
}

round(colMeans(e),4)

#书中leave-one-out的结果
loo<-c(19.55644,17.85248,18.44188,20.45424)
rbind(loo=loo,leave2=colMeans(e))

## -----------------------------------------------------------------------------
library(boot)
set.seed(100)

skew<-function(x){   #样本偏度
  n<-length(x)
  m<-mean(x)
  sum((x-m)^3)/n/(sum((x-m)^2)/n)^(3/2)
}
stat<-function(x,i) skew(x[i])   #自助法用的统计量

m<-1000
B<-999
gen<-list(norm=function(n) rnorm(n),chisq=function(n) rchisq(n,5))   #两种总体
tv<-c(norm=0,chisq=sqrt(8/5))   #真实的偏度

res<-NULL
for(n in c(20,50)){
  for(g in names(gen)){
    covm<-matrix(FALSE,m,3)   #三列依次是正态、基本、百分位区间
    ml<-matrix(0,m,3)
    mr<-matrix(0,m,3)

    for(r in 1:m){
      x<-gen[[g]](n)
      obj<-boot(x,stat,R=B)
      ci<-suppressWarnings(boot.ci(obj,type=c("norm","basic","perc")))
      lo<-c(ci$norm[2],ci$basic[4],ci$perc[4])
      hi<-c(ci$norm[3],ci$basic[5],ci$perc[5])

      covm[r,]<-lo<=tv[g]&tv[g]<=hi   #是否覆盖真值
      ml[r,]<-lo>tv[g]      #漏在左端
      mr[r,]<-hi<tv[g]      #漏在右端
    }

    #汇总覆盖率和左右漏检
    res<-rbind(res,data.frame(dist=g,n=n,cover.norm=mean(covm[,1]),
                              cover.basic=mean(covm[,2]),cover.perc=mean(covm[,3]),
                              left=mean(ml[,1]+ml[,2]+ml[,3])/3,
                              right=mean(mr[,1]+mr[,2]+mr[,3])/3))
  }
}
res

#chi-square(5)下样本偏度本身的偏差
set.seed(100)
for(n in c(20,50)){
  g1<-replicate(5000,skew(rchisq(n,5)))
  cat(n,round(mean(g1),4),round(sd(g1),4),"\n")
}

## -----------------------------------------------------------------------------
cvm_stat<-function(x,y){    #(10.14)的W^2
  n<-length(x); m<-length(y); z<-c(x,y)
  r<-sort(rank(z)[1:n])               #X的合并秩，升序
  s<-sort(rank(z)[n+1:m])-n        #Y的合并秩，扣除X占的n个
  U<-n*sum((r-1:n)^2)+m*sum((s-1:m)^2)
  U/(n*m*(n+m))-(4*m*n-1)/(6*(m+n))
}

cvm_perm<-function(x,y,B=9999){    #置换检验
  n<-length(x); N<-n+length(y); z<-c(x,y)
  t0<-cvm_stat(x,y)
  reps<-replicate(B,{
    k<-sample.int(N,n)         #随机分成两组
    cvm_stat(z[k],z[-k])
  })
  c(W2=t0,p=(1+sum(reps>=t0))/(B+1),null.mean=mean(reps),null.sd=sd(reps))
}

data(chickwts)
x<-chickwts$weight[chickwts$feed=="casein"]
y<-chickwts$weight[chickwts$feed=="sunflower"]

set.seed(123)
r1<-cvm_perm(x,y)
round(r1,4)
ks.test(x,y)$p.value
t.test(x,y)$p.value

## -----------------------------------------------------------------------------
count5_stat<-function(x,y){   #Count Five的统计量
  X<-x-mean(x); Y<-y-mean(y)
  outx<-sum(X>max(Y))+sum(X<min(Y))
  outy<-sum(Y>max(X))+sum(Y<min(X))
  max(outx,outy)
}

count5_perm<-function(x,y,B=999){   #置换p值
  n<-length(x); N<-n+length(y); z<-c(x,y)
  t0<-count5_stat(x,y)
  cnt<-replicate(B,{
    k<-sample.int(N,n)
    count5_stat(z[k],z[-k])>=t0
  })
  (1+sum(cnt))/(B+1)
}

#重做例7.15
set.seed(123)
err_classic<-mean(replicate(2000,count5_stat(rnorm(20),rnorm(30))>5))

set.seed(123)
err_perm<-mean(replicate(2000,count5_perm(rnorm(20),rnorm(30))<=0.05))
c(classic=err_classic,permutation=err_perm,
  se=sqrt(err_perm*(1-err_perm)/2000))

## -----------------------------------------------------------------------------
energy_estat<-function(x,y){   #能量统计量
  n<-length(x); m<-length(y)
  dxx<-sum(as.matrix(dist(x)))         #sum|x_i-x_j|
  dyy<-sum(as.matrix(dist(y)))         #sum|y_i-y_j|
  dxy<-sum(abs(outer(x,y,"-")))         #sum|x_i-y_j|
  E<-2*dxy/(n*m)-dxx/n^2-dyy/m^2
  c(E=E,T=(n*m/(n+m))*E)
}

energy_test<-function(x,y,B=9999){   #置换检验
  n<-length(x); N<-n+length(y); z<-c(x,y)
  t0<-energy_estat(x,y)["T"]
  TB<-replicate(B,{
    k<-sample.int(N,n)
    energy_estat(z[k],z[-k])["T"]
  })
  c(T=unname(t0),p=(1+sum(TB>=t0))/(B+1),
    null.mean=mean(TB),null.sd=sd(TB))
}

attach(chickwts)
x<-as.vector(weight[feed=="soybean"])    #大豆
y<-as.vector(weight[feed=="linseed"])    #亚麻籽
detach(chickwts)
z<-c(x,y)                    #合并样本
c(n_x=length(x),n_y=length(y),mean_x=mean(x),mean_y=mean(y))

set.seed(123)
round(energy_test(x,y),4)
energy_estat(x,y)["E"]
c(t=t.test(x,y)$p.value,wilcox=wilcox.test(x,y)$p.value)

## -----------------------------------------------------------------------------
rw_metropolis_laplace<-function(n,sigma,x0=0){
  x<-numeric(n); x[1]<-x0; acc<-0L
  for(i in 2:n){
    y<-x[i-1]+rnorm(1,0,sigma)          #对称提议
    if(log(runif(1))< -abs(y)+abs(x[i-1])){   #接受比=密度比
      x[i]<-y; acc<-acc+1L
    }else x[i]<-x[i-1]
  }
  list(chain=x,acc.rate=acc/(n-1))
}

sig<-c(0.1,0.5,1,2,5,10,50)
tab<-t(sapply(seq_along(sig),function(i){
  set.seed(123+i)
  o<-rw_metropolis_laplace(20000,sig[i])
  c(sigma=sig[i],acc=o$acc.rate,
    ac1=cor(o$chain[-1],o$chain[-length(o$chain)]),
    mean=mean(o$chain))
}))
round(tab,3)

## -----------------------------------------------------------------------------
gelman_rubin<-function(chains){   #chains的每一列是一条链
  n<-nrow(chains); m<-ncol(chains)
  W<-mean(apply(chains,2,var))
  B<-n*var(colMeans(chains))
  sqrt(((n-1)/n*W+B/n)/W)
}

run_gr_mh<-function(sigma,kmax=40,step=500,mchains=4){
  ch<-sapply(1:mchains,function(j)
    rw_metropolis_laplace(kmax*step,sigma)$chain)
  for(k in 2:kmax){
    R<-gelman_rubin(ch[1:(k*step),])
    if(R<1.2) return(c(Rhat=R,length=k*step))
  }
  c(Rhat=R,length=kmax*step)
}

for(s in c(0.5,1,2,5)){set.seed(123); print(c(sigma=s,run_gr_mh(s)))}

## -----------------------------------------------------------------------------
gibbs_binbeta<-function(n_iter,n=16,a=2,b=2,x0=8,y0=0.5){
  x<-integer(n_iter); y<-numeric(n_iter)
  x[1]<-x0; y[1]<-y0
  for(i in 2:n_iter){
    x[i]<-rbinom(1,size=n,prob=y[i-1])          #x|y ~ Bin(n,y)
    y[i]<-rbeta(1,shape1=x[i]+a,shape2=n-x[i]+b) #y|x ~ Beta(x+a,n-x+b)
  }
  data.frame(x=x,y=y)
}

run_gr_gibbs<-function(kmax=30,step=200,mchains=4){
  ch<-sapply(1:mchains,function(j) gibbs_binbeta(kmax*step)$y)
  for(k in 2:kmax){
    R<-gelman_rubin(ch[1:(k*step),])
    if(R<1.2) return(list(Rhat=R,len=k*step,y=ch[1:(k*step),]))
  }
  list(Rhat=R,len=kmax*step,y=ch)
}

set.seed(123)
g<-run_gr_gibbs()
c(Rhat=g$Rhat,len=g$len,mean_y=mean(g$y),
  lo=quantile(g$y,.025),hi=quantile(g$y,.975))
set.seed(123); mean(gibbs_binbeta(g$len)$x)

## -----------------------------------------------------------------------------
set.seed(123)
x<-c(0.5,1,5,10,50,100)

data.frame(x=x,
           log_exp=log(exp(x)),diff1=log(exp(x))-x,  #先取指数再取对数
           exp_log=exp(log(x)),diff2=exp(log(x))-x)  #先取对数再取指数

c(identical(log(exp(x)),x),identical(exp(log(x)),x),  #是否完全相等
  isTRUE(all.equal(log(exp(x)),x)),isTRUE(all.equal(exp(log(x)),x)))  #是否近似相等

## -----------------------------------------------------------------------------
set.seed(123)
term<-function(k,a){  #级数的第k项,k可向量
  d<-length(a)
  L<-(k+1)*log(sum(a^2))-lgamma(k+1)-k*log(2)-log((2*k+1)*(2*k+2))
  (-1)^k*exp(L+lgamma(k+1.5)+lgamma((d+1)/2)-lgamma(k+d/2+1))}
series_sum<-function(a,km=60) sum(term(0:km,a))
term(0:4,c(1,2))
series_sum(c(1,2))

## -----------------------------------------------------------------------------
set.seed(123)
S_tail<-function(a,m){  #尾概率P(t(m)>c)
  pt(sqrt(a^2*m/(m+1-a^2)),df=m,lower.tail=FALSE)
}

A_of_k<-function(k,n=4000){  #求第k个交点
  f<-function(a) S_tail(a,k-1)-S_tail(a,k)
  grid<-seq(1e-8,sqrt(k)-1e-8,length.out=n)
  v<-sapply(grid,f)
  idx<-which(diff(sign(v))!=0)  #找变号区间
  roots<-sapply(idx,function(i)
    uniroot(f,c(grid[i],grid[i+1]),tol=1e-13)$root)
  roots[1]  #取第一个非零交点
}

ks<-c(4:25,100,500,1000)
A<-sapply(ks,A_of_k)

knitr::kable(data.frame(k=ks,A_k=round(A,6)),
             booktabs=TRUE,caption="交点A(k)")

## -----------------------------------------------------------------------------
set.seed(123)
t_int<-function(a,m){  #2*∫_0^{c_m} f_m(u) du
  c0<-sqrt(a^2*m/(m+1-a^2))  #积分上限
  const<-exp(lgamma((m+1)/2)-lgamma(m/2)-0.5*log(pi*m))
  const*integrate(function(u) (1+u^2/m)^(-(m+1)/2),0,c0,
                  rel.tol=1e-11,subdivisions=800)$value
}

A_int<-function(k,n=400){  #用积分形式求交点
  f<-function(a) t_int(a,k-1)-t_int(a,k)
  grid<-seq(1e-6,sqrt(k)-1e-6,length.out=n)
  v<-sapply(grid,f)
  idx<-which(diff(sign(v))!=0)
  uniroot(f,c(grid[idx[1]],grid[idx[1]+1]),tol=1e-10)$root
}

Aint<-sapply(ks,A_int)
knitr::kable(data.frame(k=ks,A_k=round(A,6),
                        A_integral=round(Aint,6),
                        diff=format(Aint-A,digits=3)),
             booktabs=TRUE,caption="积分法与A(k)的比较")

## -----------------------------------------------------------------------------
set.seed(123)
cauchy_cdf<-function(x,eta=0,theta=1){  #位置参数eta、尺度参数theta
  dens<-function(t) 1/(theta*pi*(1+((t-eta)/theta)^2))
  sapply(x,function(xi) integrate(dens,-Inf,xi,rel.tol=1e-12)$value)
}

xs<-c(-10,-3,-1,0,1,3,10)
knitr::kable(data.frame(x=xs,
                        mine=round(cauchy_cdf(xs),10),
                        pcauchy=round(pcauchy(xs),10),
                        diff=cauchy_cdf(xs)-pcauchy(xs)),
             booktabs=TRUE,caption="自写cdf与pcauchy的比较")

## -----------------------------------------------------------------------------
set.seed(123)
library(boot)
A1<-rbind(c(2,1,1),c(1,-1,3)); b1<-c(2,3)
sol<-simplex(a=c(4,2,9),A1=A1,b1=b1,maxi=FALSE)   #maxi=FALSE表示求最小
sol$soln; sol$value

## -----------------------------------------------------------------------------
set.seed(123)
u<-c(2,2,11,0,1,1,5,2,3,0)
v<-c(3,3,12,1,2,2,6,3,4,1)

loglik<-function(lam,u,v) sum(log(exp(-lam*u)-exp(-lam*v)))   #对数似然

em<-function(u,v,lam0=0.1,tol=1e-10,maxit=500){   #EM算法
  lam<-lam0; ll<-loglik(lam,u,v)
  for(k in 1:maxit){
    A<-exp(-lam*u); B<-exp(-lam*v); D<-A-B
    EX<-1/lam+(u*A-v*B)/D          #E步：截断指数的条件期望
    lam_new<-1/mean(EX)            #M步：完全数据的MLE
    ll_new<-loglik(lam_new,u,v)
    if(abs(lam_new-lam)<tol){lam<-lam_new; ll<-ll_new; break}
    lam<-lam_new; ll<-ll_new
  }
  list(estimate=lam,iter=k,loglik=ll)
}
em(u,v)

## -----------------------------------------------------------------------------
set.seed(123)
dl<-function(lam,u,v){            #一阶导
  A<-exp(-lam*u); B<-exp(-lam*v); D<-A-B
  sum((-u*A+v*B)/D)
}
d2l<-function(lam,u,v){           #二阶导
  A<-exp(-lam*u); B<-exp(-lam*v); D<-A-B
  N<--u*A+v*B
  sum((u^2*A-v^2*B)/D-(N/D)^2)
}
nr<-function(u,v,lam0=0.1,tol=1e-10,maxit=100){   #Newton-Raphson
  lam<-lam0
  for(k in 1:maxit){
    lam_new<-lam-dl(lam,u,v)/d2l(lam,u,v)
    if(abs(lam_new-lam)<tol){lam<-lam_new; break}
    lam<-lam_new
  }
  list(estimate=lam,iter=k,loglik=loglik(lam,u,v))
}
nr(u,v)

## -----------------------------------------------------------------------------
set.seed(123)
starts<-c(0.02,0.05,0.10,0.30,0.50,1.00)
safe<-function(f,...){                 #发散时返回NA
  r<-tryCatch(f(...),error=function(e) NULL)
  if(is.null(r)||!is.finite(r$estimate)) return(c(iter=NA,est=NA,ll=NA))
  c(iter=r$iter,est=r$estimate,ll=r$loglik)
}
res<-t(sapply(starts,function(s){
  e<-safe(em,u,v,lam0=s); n<-safe(nr,u,v,lam0=s)
  c(lam0=s,em_iter=e["iter"],nr_iter=n["iter"],
    em_est=round(e["est"],6),nr_est=round(n["est"],6),
    loglik=round(e["ll"],5))
}))
res<-as.data.frame(res)
res[is.na(res)]<-"发散"
knitr::kable(res,booktabs=TRUE,
  col.names=c("初值","EM迭代","NR迭代","EM估计","NR估计","对数似然"),
  caption="EM与Newton-Raphson的比较（同一初值）")

## -----------------------------------------------------------------------------
set.seed(123)
suppressPackageStartupMessages(library(nloptr))
eval_f<-function(x) 4*x[1]-3*x[2]                 #目标函数
eval_grad_f<-function(x) c(4,-3)                    #目标梯度
eval_g<-function(x) c(x[1]+x[2]-4,                     #三个约束写成 g(x)<=0
                      -(x[2]+7),
                      (x[1]-3)^2-x[2]-1)
eval_jac_g<-function(x) rbind(c(1,1),c(0,-1),c(2*(x[1]-3),-1))   #约束的 Jacobi 矩阵
opts<-list("algorithm"="NLOPT_LD_SLSQP","xtol_rel"=1e-12)
res<-nloptr(x0=c(2,2),eval_f=eval_f,eval_grad_f=eval_grad_f,
            eval_g_ineq=eval_g,eval_jac_g_ineq=eval_jac_g,opts=opts)
c(x1=res$solution[1],x2=res$solution[2],fmin=res$objective,iter=res$iterations)

## -----------------------------------------------------------------------------
set.seed(123)
xs<-res$solution
gval<-function(x) c(4-x[1]-x[2], x[2]+7, -(x[1]-3)^2+x[2]+1)   #原来的 g_i>=0 形式
dg<-function(x) rbind(c(-1,-1),c(0,1),c(-2*(x[1]-3),1))     #各约束梯度
act<-which(abs(gval(xs))<1e-8)        #起作用约束
M<-t(dg(xs)[act,,drop=FALSE])
mu<-qr.solve(M,c(4,-3))         #反解乘子
c(act=paste(act,collapse="+"),mu1=round(mu[1],6),mu3=round(mu[2],6))

## -----------------------------------------------------------------------------
set.seed(123)
x1<-seq(0,4,length.out=401); x2<-seq(-7,4,length.out=441)
grid<-expand.grid(x1=x1,x2=x2)
ok<-apply(grid,1,function(x) all(gval(x)>=-1e-12))        #可行点
val<-apply(grid[ok,],1,function(x) eval_f(x))
best<-grid[ok,][which.min(val),]
c(可行点数=sum(ok), x1=best$x1, x2=best$x2, fmin=min(val))

## -----------------------------------------------------------------------------
set.seed(123)
x1<-0; x2<-2                        #两个已知点
y1<-1; d1<-2; d2<-6                   #函数值与两处导数值
b2<-(d1-d2)/(2*(x1-x2))                    #beta2
b1<-d1-2*b2*x1                                #beta1
b0<-y1-b1*x1-b2*x1^2                         #beta0
xstar<--b1/(2*b2)                        #最小值点
xstar2<-(x1*d2-x2*d1)/(d2-d1)
phi<-function(x) b0+b1*x+b2*x^2
dphi<-function(x) b1+2*b2*x
c(beta2=b2,beta1=b1,beta0=b0,xstar=xstar,xstar2=xstar2,
  dphi_at_xstar=dphi(xstar),phimin=phi(xstar))

## -----------------------------------------------------------------------------
set.seed(123)
phi<-function(x) b0+b1*x+b2*x^2          #由上面系数确定的二次函数
opt5<-optimize(phi,c(-5,5))                   #一维搜索
c(xmin=opt5$minimum,fmin=opt5$objective,xstar_formula=xstar)

## -----------------------------------------------------------------------------
set.seed(123)
A<-diag(c(2,6))                   #f(x)=0.5*x'Ax, 梯度 Ax
x<-c(4,2); G<-numeric(0)
for(t in 1:6){
  gt<- -as.vector(A%*%x)                   #负梯度方向
  G<-rbind(G,gt)
  al<-sum(gt^2)/sum(gt*(A%*%gt))        #精确线搜索的步长
  x<-x+al*gt
}
G<-as.matrix(G)
dots<-rowSums(G[-nrow(G),,drop=FALSE]*G[-1,,drop=FALSE])   #相邻方向内积
knitr::kable(data.frame(iter=1:length(dots),inner_product=dots),
             booktabs=TRUE,digits=15,
             caption="相邻两次最速下降方向的内积")

## -----------------------------------------------------------------------------
set.seed(123)
suppressWarnings(suppressPackageStartupMessages(library(Rcpp)))
suppressWarnings(suppressPackageStartupMessages(library(microbenchmark)))

gibbsR<-function(N,a,b,n,x0=0){
  x<-integer(N);y<-numeric(N)
  xt<-x0;yt<-0.5
  for(i in 1:N){
    xt<-rbinom(1,n,yt)                #x|y ~ Binomial(n,y)
    yt<-rbeta(1,xt+a,n-xt+b)          #y|x ~ Beta(x+a,n-x+b)
    x[i]<-xt;y[i]<-yt
  }
  cbind(x=x,y=y)
}

cppFunction('
NumericMatrix gibbsC(int N,double a,double b,int n,int x0=0){
  NumericMatrix out(N,2);
  int xt=x0;double yt=0.5;
  for(int i=0;i<N;i++){
    xt=(int)R::rbinom((double)n,yt);
    yt=R::rbeta((double)xt+a,(double)(n-xt)+b);
    out(i,0)=xt;out(i,1)=yt;
  }
  return out;
}')

N<-10000;a<-2;b<-3;n<-16
rchain<-gibbsR(N,a,b,n)
cchain<-gibbsC(N,a,b,n)
b1<-1001
c(r_mean=mean(rchain[b1:N,1]),c_mean=mean(cchain[b1:N,1]),
  r_sd=sd(rchain[b1:N,2]),c_sd=sd(cchain[b1:N,2]))

## -----------------------------------------------------------------------------
set.seed(123)
par(mfrow=c(1,2),mar=c(4,4,2,1))
qqplot(rchain[b1:N,1],cchain[b1:N,1],main="QQ plot: x",xlab="R",ylab="Rcpp",pch=20,cex=.3)
abline(0,1,col="red")
qqplot(rchain[b1:N,2],cchain[b1:N,2],main="QQ plot: y",xlab="R",ylab="Rcpp",pch=20,cex=.3)
abline(0,1,col="red")

## -----------------------------------------------------------------------------
set.seed(123)
mb<-microbenchmark(R=gibbsR(2000,a,b,n),Cpp=gibbsC(2000,a,b,n),times=20)
res<-aggregate(time~expr,mb,function(z)round(median(z)/1e6,1))
res$ratio<-round(res[[2]]/min(res[[2]]),1)
knitr::kable(res,booktabs=TRUE,col.names=c("版本","中位耗时(ms)","相对速度"),
             caption="R与Rcpp版本的计算时间（链长2000,20次重复）")

