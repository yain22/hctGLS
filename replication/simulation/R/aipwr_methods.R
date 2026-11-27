# AIPW-R: pooled control regression and working variance ratio rho=1.
# Known randomization e=.5; source probability refers to the assembled sample.
fit_aipwr <- function(trial, external, degree=1L) {
  nR <- nrow(trial)
  data <- rbind(data.frame(X=trial$X,Y=trial$Y,A=trial$A,R=1L),
                data.frame(X=external$X,Y=external$Y,A=0L,R=0L))
  data$X2 <- data$X^2
  basis <- if (degree==1L) 'X' else c('X','X2')
  treated <- data$R==1L & data$A==1L
  control <- data$A==0L
  m1_fit <- lm(reformulate(basis,'Y'),data=data[treated,])
  mP_fit <- lm(reformulate(basis,'Y'),data=data[control,])
  p_fit <- glm(reformulate(basis,'R'),data=data,family=binomial(),
               control=glm.control(maxit=50L))
  stopifnot(p_fit$converged,all(is.finite(c(coef(m1_fit),coef(mP_fit),coef(p_fit)))))
  m1 <- predict(m1_fit,newdata=data)
  mP <- predict(mP_fit,newdata=data)
  p_raw <- predict(p_fit,type='response')
  p <- pmin(1-1e-6,pmax(1e-6,p_raw))
  e <- .5
  H <- data$R*(m1-mP)+treated/e*(data$Y-m1)-
       control*p/(1-e*p)*(data$Y-mP)
  estimate <- sum(H)/nR
  N <- nrow(data)
  phi <- (H-data$R*estimate)/(nR/N)
  group <- ifelse(treated,'T',ifelse(data$R==1L,'C','E'))
  # Center the restricted score within the three fixed-size groups.
  variance <- sum(vapply(split(phi,group),function(x) length(x)*var(x),numeric(1)))/N^2
  se <- sqrt(variance)
  stopifnot(is.finite(estimate),is.finite(se),se>0)
  c(estimate=estimate,se=se,halfwidth=qnorm(.975)*se,
    source_p_min=min(p_raw),source_p_max=max(p_raw),
    clipped_count=sum(p!=p_raw))
}
