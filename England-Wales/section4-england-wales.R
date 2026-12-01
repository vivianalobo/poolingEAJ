######################################################
#### authors: figueiredo, lobo, alves and fonseca
#### output: modelling the UK data
### data: England and Wales, 2010-2012
######################################################


library(dplyr)
library(ggplot2)
library(BayesMortalityPlus)
library(patchwork)
library(tidyverse)
require(stringr)
library(prodlim)
library(purrr)
library(tidyr)
library(scales)
require(gridExtra)

grad <- seq(0,110,20)
grad[(grad/5)%%2 != 0] <- ""
point <- format_format(big.mark = " ", decimal.mark = ".", scientific = FALSE)


### 4.2. England and Wales mortality data

#The England and Wales dataset \citep{OFS2019} contains death counts and mid-year population estimates for males and females
#by single year of age. Since \citet{forster22} analyse each year separately, we present only the 2010 results for illustration
#ses. Figure~\ref{fig:fig1} displays the crude mortality rates together with a moving-average smoother for both populations. 
#The smoothed curves reveal the well-known mortality differential between males and females throughout most ages, with male
#mortality generally exceeding female mortality. However, at the youngest and oldest ages, where exposure is lower and 
#mortality rates are more variable, the crude observations exhibit substantial fluctuations and occasional local crossings 
#between the two populations.

#-------------------------------------------------------------------------------------------------------------
### read mortality dataset
dx <- read.csv("deaths_MYB2.csv")
Ex <- read.csv("MYB2_mais_OLDAGE.csv")

dx.all = dx %>%
  dplyr::select(!X) %>% 
  pivot_longer(cols = starts_with("X"), values_to = "dx", names_to = "year") %>%
  mutate(year = substring(year, 2)) %>%
  filter(Age != '105+' & Age != '0') %>%
  mutate(age = as.numeric(Age)) %>%
  dplyr::select(age, sex, year, dx)

Ex.all = Ex %>%
  dplyr::select(!X) %>% 
  pivot_longer(cols = starts_with("population_"), values_to = "Ex", names_to = "year") %>%
  mutate(year = str_remove(year, "population_")) %>%
  filter(age != 105 & age !=0 )

mx = dx.all %>% 
  left_join(Ex.all, by = c("sex", "age", "year")) %>%
  mutate(mx = dx/Ex) %>%
  mutate(sex = as.character(sex))


mx.2010<- mx %>%filter(year == 2010)

mx2010.<- mx.2010 %>%
  filter(age <=30)
mx2010..<- mx.2010 %>%
  filter(age >=80)

mx.2010$group<- "age 1-104"
mx2010.$group<- "age < 30"
mx2010..$group<- "age  80+"


##### moving average
library(zoo)
mx.smooth2010 <- mx.2010 %>%
  group_by(sex) %>%
  arrange(age) %>%
  group_modify(~{
    
    dados <- .x
    
    d1 <- dados %>%
      filter(age <= 30)
    
    d1$mx.fit <- rollapply(
      d1$mx,
      width = 2.5,
      FUN = mean,
      partial = TRUE,
      align = "center"
    )
    
    d2 <- dados %>%
      filter(age > 30 & age <= 80)
    
    d2$mx.fit <- rollapply(
      d2$mx,
      width = 5,
      FUN = mean,
      partial = TRUE,
      align = "center"
    )
    
    d3 <- dados %>%
      filter(age > 80)
    
    d3$mx.fit <- rollapply(
      d3$mx,
      width = 3,
      FUN = mean,
      partial = TRUE,
      align = "center"
    )
    
    bind_rows(d1, d2, d3)
    
  })


mx2010smooth.<- mx.smooth2010 %>%
  filter(age <=30)
mx2010smooth..<- mx.smooth2010 %>%
  filter(age >=80)

mx.smooth2010$group<- "age 1-104"
mx2010smooth.$group<- "age < 30"
mx2010smooth..$group<- "age  80+"

plot.UKdata<- function(data, smooth){
  
  ymin <- 10^floor(log10(min(data$mx[data$mx > 0], na.rm = TRUE)))
  ymax <- 10^ceiling(log10(max(data$mx, na.rm = TRUE)))
  
  exp_min <- floor(log10(ymin))
  exp_max <- ceiling(log10(ymax))
  
  if((exp_max - exp_min) < 2){
    exp_min <- exp_min - 1
    exp_max <- exp_max + 1
  }
  
  breaks_y <- 10^(exp_min:exp_max)
  
  g1<- ggplot(data=data, aes(x=age, y =  mx, col = sex)) + 
    geom_point(size = 1.8) + 
    theme_classic(base_size = 20) + 
    geom_line(data=smooth,aes(x = age,y = mx.fit, col = sex),linewidth = 1.2) +
    scale_y_continuous(expression("log rate"), limits = c(min(breaks_y), max(breaks_y)),
                       breaks = breaks_y) +
    scale_x_continuous("Age", breaks = seq(0, 110, by = 20), labels = grad) +
    scale_color_manual(name="sex",
                       labels=c("male","female"),
                       values=c("steelblue","tomato"))+
    theme(legend.position = "none", strip.background=element_rect(colour="black",
                                                                  fill="gray87"), panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.title=element_blank(),
          legend.text=element_text(size=rel(1)),
          axis.title = element_text(color = "black"),#, size = 14),
          axis.text = element_text(color="black"))+ #,size=14))+
    facet_wrap(~group)
  return(g1)
}



plot.UKdata <- function(data, smooth){
  
  ymin <- floor(min(log(data$mx), na.rm = TRUE))
  ymax <- ceiling(max(log(data$mx), na.rm = TRUE))
  
  if((ymax - ymin) < 4){
    ymin <- ymin - 1
    ymax <- ymax + 1
  }
  
  breaks_y <- seq(ymin, ymax, by = 2)
  
  g1 <- ggplot(data = data,
               aes(x = age,
                   y = log(mx),
                   col = sex)) +
    
    geom_point(size = 1.8) +
    
    geom_line(data = smooth,
              aes(x = age,
                  y = log(mx.fit),
                  col = sex),
              linewidth = 1.2) +
    
    scale_y_continuous(
      expression("log rate"),
      limits = c(ymin, ymax),
      breaks = breaks_y
    ) +
    
    scale_x_continuous(
      "Age",
      breaks = seq(0,110,by=20),
      labels = grad
    ) +
    
    scale_color_manual(
      name = "sex",
      labels = c("male","female"),
      values = c("steelblue","tomato")
    ) +
    
    theme_classic(base_size = 20) +
    
    theme(
      legend.position = "none",
      strip.background = element_rect(
        colour = "black",
        fill = "gray87"
      ),
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 1
      ),
      legend.title = element_blank(),
      legend.text = element_text(size = rel(1)),
      axis.title = element_text(color = "black"),
      axis.text = element_text(color = "black")
    ) +
    
    facet_wrap(~group)
  
  return(g1)
}

# Figure 9: Mortality rates for England and Wales (E+W) for ages 1-104 and year 2010. 
#The second and third columns zoom in on ages 40- and 80+, respectively. 
#Blue and red dots represent crude mortality rates for male and female populations. 
#Solid lines represent a moving average smoothing.
plot.UKdata(mx.2010, mx.smooth2010)
plot.UKdata(mx2010., mx2010smooth.)
plot.UKdata(mx2010..,mx2010smooth..)

#====================================================================================
### 4.2.1 Mortality modelling and extrapolation at advanced ages

#In this study, the univariate and multivariate state-space models are applied to UK male and female mortality data, 
#with emphasis on extrapolation at advanced ages and the impact of information sharing between populations. 
#Following \citet{forster22}, we consider both the complete dataset (ages 1--104) and a restricted dataset (ages 1--100), 
#illustrating how arbitrary termination ages may affect old-age mortality extrapolation under separate univariate fitting. 



#Following \citet{forster22}, we consider both the complete dataset (ages 1--104) and a restricted dataset (ages 1--100), 
#illustrating how arbitrary termination ages may affect old-age mortality extrapolation under separate univariate fitting.
#Figure 10 illustrates the fits resulting from different discounting strategies for the restricted data set (1-100) and 
#complete dataset (0-104), with unplausible crossing at older ages for male and female mortality curves. 
delta = c(0.8, 0.85, 0.9, 0.95)
## configuration discount factor - scenario 1: dataset (ages 1--104)
d12 = rep(c(0.99, 0.8, 0.85, 0.99), c(5, 30, 50, 19))
#### configuration discount factor - scenario 2:  dataset (ages 1--100)
d22 = rep(c(0.99, 0.8, 0.85, 0.99), c(5, 30, 50, 15))


# Refit the univariate models from the supplied CSVs.
df.mx<- mx %>%
     mutate(log.mx=log(mx))

y.2010m<- df.mx %>%
     filter(year=='2010', sex=='1') %>%
  dplyr:: select(age,log.mx)
y.2010f<- df.mx %>%
  filter(year=='2010', sex=='2') %>%
  dplyr:: select(age, log.mx)
y.2011m<- df.mx %>%
  filter(year=='2011', sex=='1') %>%
  dplyr:: select(age,log.mx)
y.2011f<- df.mx %>%
  filter(year=='2011', sex=='2') %>%
  dplyr::  select(age, log.mx)
y.2012m<- df.mx %>%
  filter(year=='2012', sex=='1') %>%
  dplyr::  select(age,log.mx)
y.2012f<- df.mx %>%
  filter(year=='2012', sex=='2') %>%
  dplyr::  select(age, log.mx)

source("predict_dlm.R")
source("fitUnivariate.R")

#--------------------------------
## Figure 10: The univariate SSM fits extrapolated to age 120 with 95\% predictive intervals (shaded area) for
#fixed discount factors $\delta=(0.80,0.90,0.95)$ and age-varying factors
#($\delta_{1,1:5}=0.99$, $\delta_{2,6:35}=0.80$, $\delta_{3,36:85}=0.85$, $\delta_{4,86+}=0.99$),
#for the restricted dataset (0-100) and complete dataset (0-104) for male (blue) and female (red) populations.

mx.m2010<- mx %>%
  filter(year=='2010', sex=='1') %>%
  dplyr::  select(age,mx)

mx.f2010<- mx %>%
  filter(year=='2010', sex=='2') %>%
  dplyr::select(age,mx)


### data output - scenario 1 - male 2010
d1<-qx.m2010[[1]]; d2<-qx.m2010[[2]]; d3<-qx.m2010[[3]]; d4<-qx.m2010[[4]];
d5<- qx.m2010.d12
qx1.m.all<- bind_rows(d1,d3,d4,d5, .id="id")
### data output - scenario 2 - male 2010
d1<-qx2.m2010[[1]]; d2<-qx2.m2010[[2]]; d3<-qx2.m2010[[3]]; d4<-qx2.m2010[[4]];
d5<- qx2.m2010.d22
qx2.m.all<- bind_rows(d1,d3,d4,d5, .id="id")


### data output - scenario 1 - female 2010
d1<-qx.f2010[[1]]; d2<-qx.f2010[[2]]; d3<-qx.f2010[[3]]; d4<-qx.f2010[[4]];
d5<- qx.f2010.d12
qx1.f.all<- bind_rows(d1,d3,d4,d5, .id="id")
### data output - scenario 2 - female 2010
d1<-qx2.f2010[[1]]; d2<-qx2.f2010[[2]]; d3<-qx2.f2010[[3]]; d4<-qx2.f2010[[4]];
d5<- qx2.f2010.d22
qx2.f.all<- bind_rows(d1,d3,d4,d5, .id="id")

#> 80+
###scenario 1: 1-104 ano 2010
ggplot() +
  geom_point(data = mx.f2010 %>%
               filter(age>=80), aes(x = age, y = log(mx)), col = "tomato") +
  geom_point(data = mx.m2010 %>%
               filter(age>=80), aes(x = age, y = log(mx)), col = "steelblue", ) +
  geom_line(data=qx1.f.all %>%
              filter(age>=80), aes(x=age, y =  log(-log(1 - qx.fitted)), col = id), col="tomato") +
  geom_line(data=qx1.m.all %>%
              filter(age>=80), aes(x=age, y =  log(-log(1 - qx.fitted)), col = id), col="steelblue") +
  geom_ribbon(data = qx1.f.all %>%
                filter(age>=80), aes(x = age,  ymin = log(-log(1 - qx.lower)),
                                     ymax = log(-log(1 - qx.upper)), fill="tomato"), alpha = 0.25) +
  geom_ribbon(data = qx1.m.all %>%
                filter(age>=80), aes(x = age,  ymin = log(-log(1 - qx.lower)),
                                     ymax = log(-log(1 - qx.upper)), fill= "steelblue"), alpha = 0.25) +
  scale_color_manual(values=c("steelblue", "tomato"), labels=c("male", "female"))+
  scale_fill_manual(values=c("steelblue","tomato"), labels=c("male", "female")) +
  theme_classic(base_size = 20) +
  scale_y_continuous(expression("log rate")) +
  scale_x_continuous("Age", breaks = seq(80, 120, by = 20)) +
  theme(legend.position = c(0.95, 0.20),
        strip.background=element_rect(colour="black",
                                      fill="gray87"), panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
        legend.title=element_blank(),
        legend.key.height = grid::unit(.6, "cm") ,
        legend.text=element_text(color="black", size=16),
        axis.title = element_text(color = "black", size = 16),
        axis.text = element_text(color="black",size=16))+
  facet_wrap(~id, ncol=5, labeller = labeller(id =
                                                c("1" = "0.80",
                                                  
                                                  "2" = "0.90",
                                                  "3" = "0.95",
                                                  "4" = "different per age")))


#> 80+
### scenario 2: 1-100 ano 2010
ggplot() + 

  geom_point(data = filter(mx.f2010 %>%
                             filter(age>=80), age %in% 1:100), aes(x = age, y = log(mx)), col = "tomato") +
  geom_point(data = filter(mx.m2010 %>%
                             filter(age>=80), age %in% 1:100), aes(x = age, y = log(mx)), col = "steelblue") +
  geom_point(data = filter(mx.f2010 %>%
                             filter(age>=80), age %in% 101:104), aes(x = age, y = log(mx)), col = "tomato", shape=1) +
  geom_point(data = filter(mx.m2010 %>%
                             filter(age>=80), age %in% 101:104), aes(x = age, y = log(mx)), col = "steelblue", shape=1) +
  geom_line(data=qx2.f.all %>%
              filter(age>=80), aes(x=age, y =  log(-log(1 - qx.fitted)), col = id), col="tomato") + 
  geom_line(data=qx2.m.all %>%
              filter(age>=80), aes(x=age, y =  log(-log(1 - qx.fitted)), col = id), col="steelblue") + 
  geom_ribbon(data = qx2.f.all %>%
                filter(age>=80), aes(x = age, ymin = log(-log(1 - qx.lower)),
                                     ymax = log(-log(1 - qx.upper)), fill="tomato"), alpha = 0.25) + 
  geom_ribbon(data = qx2.m.all %>%
                filter(age>=80), aes(x = age, ymin = log(-log(1 - qx.lower)),
                                     ymax = log(-log(1 - qx.upper)), fill= "steelblue"), alpha = 0.25) + 
  scale_color_manual(values=c("steelblue", "tomato"), labels=c("male", "female"))+
  scale_fill_manual(values=c("steelblue","tomato"), labels=c("male", "female")) + 
  theme_classic(base_size = 20) +
  scale_y_continuous(expression("log rate")) +
  scale_x_continuous("Age", breaks = seq(80, 120, by = 20)) + 
  theme(legend.position = c(0.95, 0.20),
        strip.background=element_rect(colour="black",
                                      fill="gray87"), panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
        legend.title=element_blank(),
        legend.key.height = grid::unit(.6, "cm") ,
        legend.text=element_text(color="black", size=16),
        axis.title = element_text(color = "black", size = 16),
        axis.text = element_text(color="black",size=16))+
  facet_wrap(~id, ncol=5, labeller = labeller(id = 
                                                c("1" = "0.80",
                                                  
                                                  "2" = "0.90",
                                                  "3" = "0.95",
                                                  "4" = "different per age")))

#----------------------------------------

### Figure 11: The multivariate SSM fit extrapolated with 95\% predictive interval (shaded area) up to  the age of 120, 
#applying age-varying $\delta_x$ and  considering convergence between male and female populations. 
#The second and third columns zoom in on ages 30- and 80+, respectively.

source("ffbs_-_bivar.R")
source("predict_bivar2_att_chain.R")
source("predict_dlm_at.R")

qx_fitted = function(fit){
  n = dim(fit$mu)[1]
   samples = fit$mu
  V.samples = fit$V
  fitted <- array(NA, dim = dim(samples))
  
  for(i in 1:dim(samples)[1]){
    for(t in 1:dim(samples)[2])
      fitted[i,t,] = exp(MASS::mvrnorm(1, mu = samples[i,t,], Sigma = V.samples[i,,]))
  }
  
  qx_fitted = apply(fitted, 2:3, quantile, probs = c(0.5, 0.025, 0.975))
  qx_fitted_m = t(qx_fitted[,,1])
  qx_fitted_f = t(qx_fitted[,,2])
  
  colnames(qx_fitted_m) = colnames(qx_fitted_f) = c("qx.fitted", "qx.lower", "qx.upper")
  
  return(list(qx_fitted_m, qx_fitted_f))
  
}

predict_conv_chain <- function(obj_pred, age, h, y_base, delta.aux,
                               V = 0.01, final_age ){
  k <- (final_age - max(age))
  cw = seq(0, 1, length.out = k)
  fit_base <- predict2.DLM(dlm(y_base, delta = delta.aux, ages = age,
                               M = nrow(obj_pred)), h = h, V = V) ##returns qx
  
  
  peso <- matrix(c(cw, rep(1, h - k)),
                 ncol = h,
                 nrow = nrow(obj_pred),
                 byrow = TRUE)
  M_pred <- obj_pred[,,1]
  F_pred <- obj_pred[,,2]
  
  M_blend <- M_pred * (1 - peso) + fit_base * peso
  F_blend <- F_pred * (1 - peso) + fit_base * peso
  
  center <- (M_blend + F_blend) / 2 
  diff   <- M_blend - F_blend 
  shrink_w <- peso
  diff_new <- (1 - shrink_w) * diff
  M_final <- center + diff_new / 2
  F_final <- center - diff_new / 2
  
  mx.m <- t(apply(M_final, 2, quantile, c(0.5, 0.025, 0.975)))
  mx.f <- t(apply(F_final, 2, quantile, c(0.5, 0.025, 0.975)))
  
  return(list(
    mx.m = mx.m,
    mx.f = mx.f
  ))
  
}


# mx.mar = mx %>% select(age, year, dx, Ex) %>%
#   group_by(age, year) %>%
#   summarise(dx = sum(dx), Ex = sum(Ex)) %>%
#   mutate(logmx = log(dx/Ex))

mx.mar <- mx %>%
  dplyr::select(age, year, dx, Ex) %>%
  dplyr::group_by(age, year) %>%
  dplyr::summarise(
    dx = sum(dx, na.rm = TRUE),
    Ex = sum(Ex, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(logmx = log(dx / Ex))

####### model
Ft = matrix(c(1, 1, 0, 0,
              1, 0, 0, 0), nrow = 2, ncol = 4, byrow = T)

Gt = matrix(c(1, 0, 1, 0,
              0, 1, 0, 1,
              0, 0, 1, 0,
              0, 0, 0, 1), nrow = 4, ncol = 4, byrow = T)

d12 <- rep(c(0.99, 0.8, 0.99), c(5, 85, 14))
w<-104

m0 = rep(0, nrow(Gt))
C0 = diag(100, nrow(Gt))
s0 = diag(2)*0.01
v0 = 3

bn = 3000; thin = 2;  bn.sample=4000 ; nit=5000
aux.names <- c("qx.fitted", "qx.lower", "qx.upper")


### USUAL
ytime=2010
df.mx<- mx %>% mutate(log.mx=log(mx))
y.m <- df.mx %>%
  dplyr::filter(year == .env$ytime, sex == "1") %>%
  dplyr::pull(log.mx)

y.f <- df.mx %>%
  dplyr::filter(year == .env$ytime, sex == "2") %>%
  dplyr::pull(log.mx)

stopifnot(length(y.m) > 0L, length(y.m) == length(y.f))

y_2010 <- cbind(Male = y.m, Female = y.f)

### running multivariate 2010
 fitB_10<- gibbsV_corrigido(y = y_2010, delta = d12, m0 = m0, C0 = C0,
                            Ft0 = Ft, Gt = Gt, nit = 5000, v0 = v0, s0 = s0, V = cov(y_2010)) 

 
 ### predict up to age 120
 h = 16
 fitB.pred.10 <- predict_bivar2_chain(y_2010, m0, C0, h, V = fitB_10$V,
                                      Ft, Gt, delta=d12, ages = 1:w)
 pred.10 <- predict_conv_chain(obj_pred = fitB.pred.10,
                               age = 1:w,
                               h = 16,
                               y_base = mx.mar %>% filter(year == 2010) %>% pull(logmx),
                               delta.aux = d12,
                               V = 0.01,
                               final_age = w)
 qxB.m1 = data.frame(age=1:(w+h), rbind(qx_fitted(fitB_10)[[1]],
                                        setNames(pred.10[[1]], aux.names)) )
 qxB.f1 = data.frame(age=1:(w+h), rbind(qx_fitted(fitB_10)[[2]],
                                        setNames(pred.10[[2]], aux.names)) )
 
 
 
 qxB.all<- bind_rows(qxB.m1,qxB.f1,
.id="id")  
 
 out<-bind_rows(qxB.all,
                .id="id1")
 out. = out %>% 
   mutate(sex = ifelse(id %in% c(1,3,5), 'male', 'female'))
 
 ## crude mortality rate 
 ## Crude mortality rate
 mx. <- mx %>%
   dplyr::mutate(id1 = rep(1:3, length.out = 624)) %>%
   dplyr::select(age, mx, sex, id1)
 mx. = mx. %>% 
   mutate(sex = ifelse(sex == 1, 'male', 'female')) 
 
### 
## 1-104 - year 2010 - multivariate
ggplot() +
  geom_point(data = mx.%>% filter(id1==1), aes(x = age, y = log(mx), color=sex)) + #, shape=sex), col="gray") +
  geom_line(data=out.%>% filter(id1==1), aes(x=age, y = log(qx.fitted), color = sex)) +
  geom_ribbon(data = out.%>% filter(id1==1), aes(x = age, ymin = log(qx.lower),
                                                 ymax = log(qx.upper), fill=sex), alpha = 0.25) + 
  theme_classic(base_size = 20) + 
  scale_y_continuous(expression("log rate")) +
  scale_x_continuous("Age", breaks = seq(0, 200, by = 20)) + 
  scale_color_manual(values=c( "tomato","steelblue"), labels=c("female", "male"))+
  scale_fill_manual(values=c("tomato","steelblue"), labels=c("female", "male")) + 
  theme(legend.position = "none", strip.background=element_rect(colour="black", fill="gray87"), 
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1), 
        legend.title=element_blank(), legend.key.height = grid::unit(.6, "cm") , 
        legend.text=element_text(color="black", size=16), 
        axis.title = element_text(color = "black", size = 14), 
        axis.text = element_text(color="black",size=14))+ 
  facet_wrap(~id1, ncol=1, labeller = labeller(id1 = c("1" = "age 1-104"
  ))) 


mx..<- mx. %>%
  filter(age<=30)
out..<- out. %>%
  filter(age<=30)

##### < 30
ggplot() +
  geom_point(data=mx..%>% filter(id1==1), aes(x=age, y =  log(mx), col=sex)) +
  geom_line(data=out..%>% filter(id1==1), aes(x=age, y = log(qx.fitted), color = sex)) +
  theme_classic(base_size = 20) +
  geom_hline(yintercept=1, linetype='dashed', col = 'black')+
  geom_ribbon(data = out..%>% filter(id1==1), aes(x = age, ymin = log(qx.lower), ymax = log(qx.upper), fill=sex), alpha = 0.25) +
  scale_y_continuous(expression("log rate"), limits = c(-10, -6)) +
  scale_x_continuous("Age", breaks = seq(0, 30, by = 10))+
  scale_color_manual(values=c( "tomato","steelblue"), labels=c("female", "male"))+
  scale_fill_manual(values=c("tomato","steelblue"), labels=c("female", "male")) +
  theme(legend.position = "none",
        strip.background=element_rect(colour="black",
                                      fill="gray87"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
        legend.title=element_blank(),
        legend.key.height = grid::unit(.6, "cm") ,
        legend.text=element_text(color="black", size=16),
        axis.title = element_text(color = "black", size = 16),
        axis.text = element_text(color="black",size=16))+
  facet_wrap(~id1, ncol=1, labeller = labeller(id1 = c("1" = "age < 30"))) 

#### > 80+
mx..<- mx. %>%
  filter(age >=80)
out..<- out. %>%
  filter(age>=80)
ggplot() + 
  geom_point(data = mx..%>% filter(id1==1), aes(x = age, y = log(mx), color=sex)) + #, shape=sex), col="gray") +
  geom_line(data=out..%>% filter(id1==1), aes(x=age, y = log(qx.fitted), color = sex)) +
  geom_ribbon(data = out..%>% filter(id1==1), aes(x = age, ymin = log(qx.lower), ymax = log(qx.upper), fill=sex), alpha = 0.25) + 
  theme_classic(base_size = 20) + 
  scale_y_continuous(expression("log rate")) +
  scale_x_continuous("Age", breaks = seq(0, 200, by = 10)) + 
  scale_color_manual(values=c( "tomato","steelblue"), labels=c("female", "male"))+
  scale_fill_manual(values=c("tomato","steelblue"), labels=c("female", "male")) + 
  theme(legend.position = c(0.8,0.15), strip.background=element_rect(colour="black", fill="gray87"), 
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1), 
        legend.title=element_blank(), legend.key.height = grid::unit(.6, "cm") , 
        legend.text=element_text(color="black", size=16), 
        axis.title = element_text(color = "black", size = 14), 
        axis.text = element_text(color="black",size=14))+ 
  facet_wrap(~id1, ncol=3, labeller = labeller(id1 = c("1" = "age 80+"))) 
graphics.off()

############################################################
## MCMC diagnostic summaries for the bivariate model
## State labels must follow the order used in the model
############################################################

### Table D.5  - Appendix D
diagnose_bivariate <- function(fit, state_labels = paste0("theta_", seq_len(dim(fit$theta)[3]))) {
  
  stopifnot(length(dim(fit$theta)) == 3L, length(dim(fit$V)) == 3L, dim(fit$theta)[1] == dim(fit$V)[1], dim(fit$V)[2] == dim(fit$V)[3], length(state_labels) == dim(fit$theta)[3], !anyDuplicated(state_labels))
  
  S <- dim(fit$theta)[1]
  J <- dim(fit$V)[2]
  components <- list()
  
  ## Latent-state components: one scalar chain per age
  for (r in seq_along(state_labels)) {
    components[[state_labels[r]]] <- matrix(fit$theta[, , r, drop = FALSE], nrow = S)
  }
  
  ## Distinct elements of the observation covariance matrix
  for (j in seq_len(J)) {
    for (k in j:J) {
      components[[paste0("V_", j, "_", k)]] <- matrix(fit$V[, j, k], ncol = 1L)
    }
  }
  
  results <- lapply(names(components), function(component) {
    
    chain <- coda::mcmc(components[[component]])
    ess <- coda::effectiveSize(chain)
    z <- coda::geweke.diag(chain)$z
    
    valid_ess <- ess[is.finite(ess)]
    valid_z <- z[is.finite(z)]
    
    data.frame(Component = component, N_parameters = ncol(chain), ESS_min = if (length(valid_ess)) min(valid_ess) else NA_real_, ESS_median = if (length(valid_ess)) median(valid_ess) else NA_real_, Geweke_max_abs = if (length(valid_z)) max(abs(valid_z)) else NA_real_, Geweke_outside_pct = if (length(valid_z)) 100 * mean(abs(valid_z) > 1.96) else NA_real_, Geweke_non_finite = sum(!is.finite(z)))
  })
  
  output <- do.call(rbind, results)
  rownames(output) <- NULL
  return(output)
}

## Calculate numerical diagnostics
diagnostics_B10 <- diagnose_bivariate(fit = fitB_10)

## Prepare the six columns used in the manuscript table
diagnostics_B10_table <- diagnostics_B10[, c("Component", "N_parameters", "ESS_min", "ESS_median", "Geweke_max_abs", "Geweke_outside_pct")]

diagnostics_B10_table$ESS_min <- formatC(diagnostics_B10_table$ESS_min, format = "f", digits = 0, big.mark = ",")
diagnostics_B10_table$ESS_median <- formatC(diagnostics_B10_table$ESS_median, format = "f", digits = 0, big.mark = ",")
diagnostics_B10_table$Geweke_max_abs <- formatC(diagnostics_B10_table$Geweke_max_abs, format = "f", digits = 2)
diagnostics_B10_table$Geweke_outside_pct <- formatC(diagnostics_B10_table$Geweke_outside_pct, format = "f", digits = 2)

## Percentages are omitted for individual covariance elements
covariance_rows <- grepl("^V_", diagnostics_B10_table$Component)
diagnostics_B10_table$Geweke_outside_pct[covariance_rows] <- "---"

names(diagnostics_B10_table) <- c("Component", "No. of parameters", "Minimum ESS", "Median ESS", "max |Z|", "Outside (%)")

print(diagnostics_B10_table, row.names = FALSE, right = FALSE)

##---------------------------------------------------------------------------------
### 4.2.2. Joint modelling under missing data

#To evaluate the robustness of the proposed framework under incomplete information, 
#we consider a set of missing-data scenarios based on the England and Wales female
#mortality data for 2010 (ages 1--104). Missing observations are progressively introduced
#at younger ages, as summarised in Table~\ref{st3:tab1}. The objective is to
#assess the ability of the joint model to recover plausible mortality patterns
#by borrowing information from related populations.

ytime=2010
df.mx<- mx %>% mutate(log.mx=log(mx))
y.m<- df.mx %>%
  filter(year==!!ytime, sex=='1') %>%
  select(log.mx) 
y.f<- df.mx %>% 
  filter(year==!!ytime, sex=='2') %>% 
  select(log.mx) 
y<- as.matrix(cbind(y.m,y.f)) 
yt= y ### no missing


source("fitallmodelsNoMissing.R")

# Mask female ages independently in each scenario.
missing_ages <- list(
  a = 4:8,
  b = c(4:10, 15:17),
  c = 3:16,
  d = 1:25,
  e = c(1:16, 23:41),
  f = 1:45
)
missing_fits <- lapply(missing_ages, function(ages) {
  y <- yt
  y[ages, 2] <- NA_real_
  V <- cov(y[-ages, , drop = FALSE])
  source("fitallmodelsMissing.R", local = TRUE)
  list(without_common_term = fitB.miss, with_common_term = fitB.TCmiss,
       fitted = out)
})

### Figure 12: Missing data in the female population under representative scenarios of increasing missingness. 
#SSM fits with age-varying discount factors $\delta_x$ and 95\% predictive intervals. 
#Empty dots indicate missing observations. Black dashed lines represent the fit obtained from the complete dataset.

## crude mortality rate 
mx.<- mx %>% 
  filter(year==!!ytime) %>%
  dplyr::select(age,mx,sex) 
mx.<- mx. %>%
  mutate(sex = ifelse(sex == 1, 'male', 'female'))
mx.. = mx. %>% 
  filter(age <= 30)

mx..f<- mx. %>%
  filter(sex=="female", age<=30)
mx..m<- mx. %>%
  filter(sex=="male", age<=30)

### Fitted curves for scenario (a)
out <- missing_fits$a$fitted
out. = out %>% 
  mutate(sex = ifelse(id == 1, 'male', 'female')) %>%
  filter(age <=35)
out..<- out. %>%
  filter(sex=="female")

## fitted no missing 
outAll<-bind_rows(qxB.all,qxBTC.all,
                  .id="id1")
outAll = outAll %>% 
  mutate(sex = ifelse(id == 1, 'male', 'female')) 
outAll.. = outAll %>% 
  mutate(sex = ifelse(id == 1, 'male', 'female')) %>%
  filter(sex=='female', age <=35)

ggplot(NULL, aes(x = 1:30)) +
  geom_point(data = filter(mx..f, (age %in% 4:8)), aes(x = age, y = log(mx), color="female"), size=1.7, shape=1) +
  geom_point(data = filter(mx..f, !(age %in% 4:8)), aes(x = age, y = log(mx), color="female")) +
  geom_point(data = mx..m, aes(x = age, y = log(mx), color = "male"))+ #, linetype = "male")) +
  geom_line(data = out., aes(x = age, y = log(qx.fitted), color = sex)) +#, linetype = sex)) +
  geom_line(data = outAll.., aes(x = age, y = log(qx.fitted), color = "no missing"), linetype = "dashed",linewidth = 0.7) +
  geom_ribbon(data = out.., aes(x = age, ymin = log(qx.lower), ymax = log(qx.upper)), fill = "tomato", alpha = 0.25, inherit.aes = FALSE) +
  
  theme_classic(base_size = 20) +
  scale_y_continuous(expression("log rate"), labels = scales::comma) +
  scale_x_continuous("Age", breaks = seq(0, 40, by = 10)) +
  scale_color_manual(values = c("female" = "tomato", "male" = "steelblue", "no missing" = "black")) +
  scale_linetype_manual(values = c("female" = "solid", "male" = "solid", "no missing" = "dashed"), guide="none") +
  
  theme( legend.position = c(0.88, 0.2),
         strip.background = element_rect(colour = "black", fill = "gray87"),
         panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
         legend.title = element_blank(),
         legend.key.height = grid::unit(.6, "cm"),
         legend.text = element_text(color = "black", size = 16),
         axis.title = element_text(color = "black", size = 16),
         axis.text = element_text(color = "black", size = 16)) +
  facet_wrap(~id1, ncol = 4, labeller = labeller(id1 = c(
    "1" = "Usual",
    "2" = "Common term")))
