library(hctGLS)

near <- function(x, y, tol=1e-9)
    stopifnot(isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance=tol)))
fails <- function(x) stopifnot(inherits(try(force(x), silent=TRUE), "try-error"))

x <- c(-2, -1, 0, 1, 2, 3)
y <- c(1.1, 0.6, 2.1, 1.8, 3.4, 3.1)
pi <- c(.2, .3, .55, .7, .6, .8)
E <- external_regression(y, h=x, inclusion_prob=pi)
Z <- cbind(1, x)
w <- 1/pi
bread <- solve(crossprod(Z, w*Z))
slope <- drop(bread %*% crossprod(Z, w*y))
scores <- Z*(w*(y-drop(Z %*% slope)))
near(E$gamma, slope)
near(E$Vgamma, bread %*% crossprod(scores) %*% bread)
finite <- external_regression(y, h=x, inclusion_prob=pi, variance="finite_frame")
near(finite$Vgamma, bread %*% crossprod(sqrt(1-pi)*scores) %*% bread)

# Measuring the same baseline in different units rescales its coefficient
# and covariance. A common outcome shift cancels from the treatment contrast.
unit_x <- c(-2:2, -1:3)
unit_y <- c(3,9,5,10,7,3,1,4,6,4)
unit_a <- rep(c(1,0), each=5)
unit_ext_y <- c(1,4,2,5,3,6)
for (v in c("sandwich", "finite_frame")) {
    ordinary <- external_regression(unit_ext_y, x, pi, variance=v)
    trial <- trial_moments(unit_y, unit_a, unit_x, ordinary)
    reference <- fixed_interval(gls_fit(trial, method="fixed", B=.3))
    for (unit in c(1e-18, 1, 1e18)) for (offset in c(0, 2^50)) {
        release <- external_regression(unit_ext_y+offset, x*unit, pi, variance=v)
        near(release$gamma[2]*unit, ordinary$gamma[2])
        near(release$Vgamma * outer(c(1,unit), c(1,unit)), ordinary$Vgamma)
        changed <- trial_moments(unit_y+offset, unit_a, unit_x*unit, release)
        near(fixed_interval(gls_fit(changed, method="fixed", B=.3)), reference)
    }
}

xt <- c(-2, .2, 1.1, 2, -.8, .5, 1.3, 2.1)
yt <- c(3, 1, 3.1, 4, 1.5, 2, 3.8, 5.5)
a <- rep(c(1, 0), each=4)
stack <- trial_moments(yt, a, xt, E)
internal <- trial_moments(yt, a, xt)
near(stack$Z[5], c(1, mean(xt)) %*% E$gamma)
near(stack$V[1:4, 1:4], internal$V)
unbiased <- trial_moments(yt, a, xt, E, arm_divisor="unbiased")
near(unbiased$V[1:4, 1:4], 4*internal$V/3)
C <- .01 * t(chol(internal$V))[, 1:2] %*% chol(E$Vgamma)
joint <- trial_moments(yt, a, xt, E, trial_cov=internal$V, cross_cov=C)
cross <- drop(C %*% c(1, mean(xt)))
d <- c(.5*E$gamma[2], 0, .5*E$gamma[2], 0)
near(joint$V[1:4, 5]-stack$V[1:4, 5], cross)
near(joint$V[5,5]-stack$V[5,5], 2*sum(d*cross))

# Hand-built summaries can have a different term order even when dimensions agree.
basis <- cbind(age=xt, score=xt^2)
co <- c("(Intercept)"=.6, age=-.3, score=.4)
vc <- diag(c(.20,.14,.05))
dimnames(vc) <- list(names(co),names(co))
release <- list(gamma=co,Vgamma=vc)
using <- function(rel=release, h=basis, ...) trial_moments(yt,a,h,rel,...)
original <- using()
reorder <- c(1L,3L,2L)
reordered <- list(gamma=co[reorder],Vgamma=vc[reorder,reorder])
fails(using(reordered))
fails(using(c(reordered,list(basis=colnames(basis)))))
fails(using(list(gamma=co,Vgamma=vc[reorder,reorder])))
fails(using(list(gamma=co,Vgamma=vc[reorder,reorder]), unname(basis)))
fails(using(list(gamma=co,Vgamma=matrix(vc,3,dimnames=list(NULL,names(co)[reorder])))))
fails(using(list(gamma=setNames(co,c("intercept","age","age")),Vgamma=vc)))
fails(using(list(gamma=setNames(co,c("intercept",NA,"score")),Vgamma=vc)))
fails(using(list(gamma=setNames(co,c("intercept","age","")),Vgamma=vc)))
aligned <- using(reordered,basis[,2:1])
near(tail(aligned$Z,1),tail(original$Z,1))
near(gls_fit(aligned,method="fixed",B=.3)$estimate,
     gls_fit(original,method="fixed",B=.3)$estimate)
near(using(list(gamma=setNames(co,c("", "age","score")),Vgamma=vc))$V,original$V)
near(using(list(gamma=unname(co),Vgamma=unname(vc)))$V,original$V)
tw <- original$V[1:6,1:6]
cc <- matrix(0,6,3,dimnames=list(rownames(tw), names(co)))
near(using(trial_cov=tw,cross_cov=cc)$V,original$V)
fails(using(trial_cov=tw[6:1,6:1]))
fails(using(cross_cov=cc[6:1,]))
fails(using(cross_cov=cc[,reorder]))

# The exact transported variance is the remainder after two much larger terms cancel.
scale46 <- 2^46
release_cov <- scale46 * matrix(c(9, -3, -3, 1+2^-52),2)
aa <- c(1,1,0,0)
xx <- c(2,4,2,4)
yy <- c(0,1,1,-1)
release <- list(gamma=c(0,0),Vgamma=release_cov)
native <- trial_moments(yy,aa,xx,release)
stopifnot(native$V[5,5] == 9/64)
cv <- matrix(0,4,2)
cv[4,] <- release_cov[2,]
armV <- diag(c(1,1,1,release_cov[2,2]+1))
linked <- trial_moments(yy,aa,xx,release,trial_cov=armV,cross_cov=cv)
stopifnot(linked$V[5,5] == 9/64, linked$V[4,5] == 3/64)
# Now the cancellation is between the trial-standardization term and the external term.
armV <- diag(c(9*scale46,1,0,1))
cv <- matrix(0,4,2)
cv[1,2] <- -3*scale46
joint_risk <- trial_moments(yy,aa,xx,list(gamma=c(0,2),Vgamma=diag(c(0,release_cov[2,2]))),
                            trial_cov=armV,cross_cov=cv)
stopifnot(joint_risk$V[5,5] == 9/64)

ordinary <- fixed_interval(gls_fit(stack,method="fixed",B=.5))
named <- fixed_interval(gls_fit(stack,method="fixed",B=c(bound=.5)),level=c(confidence=.95))
overridden <- fixed_interval(gls_fit(stack,method="fixed",B=.5),B=c(bound=.5))
stopifnot(identical(ordinary,named),identical(ordinary,overridden),is.finite(named["lower"]))

# Integrate over a rescaled interval to check very small central probabilities
# independently of the inverse calculation. Include positive bias allowances.
tiny_fit <- gls_fit(stack, method = "full")
for (u in c(0, .3, 4, 9, 20, 38, 45)) {
    B <- u * tiny_fit$se / abs(tiny_fit$external_coefficient)
    for (level in c(1e-300, 1e-20, 1e-7)) {
        h <- fixed_interval(tiny_fit, B = B, level = level)[["critical"]]
        p <- if (h < 1) h * integrate(function(t) dnorm(h*t-u), -1, 1,
                                      rel.tol = 1e-10, abs.tol = 0)$value else
            pnorm(h-u) - pnorm(-h-u)
        stopifnot(h > 0, abs(p / level - 1) < 1e-8)
    }
    level <- 1 - .Machine$double.eps / 2
    h <- fixed_interval(tiny_fit, B = B, level = level)[["critical"]]
    stopifnot(abs((pnorm(u-h) + pnorm(-u-h)) / (1-level) - 1) < 1e-8)
}
degenerate <- gls_fit(stack,method="fixed",B=.5)
degenerate$se <- 0
fails(fixed_interval(degenerate))

# Products must keep their low-order bits until after cancellation.
K <- 2^54
translated <- trial_moments(yy,aa,rep(K+4,4),
                            list(gamma=c(-(.75*K+4),.75),Vgamma=diag(2)))
stopifnot(unname(tail(translated$Z,1)) == -1)

# The observable stack rounds 2+2^-55 to 2. Its independent external summary
# still has positive variance and determines a nonsingular GLS experiment.
arm8 <- rep(c(1,0),each=4)
base8 <- rep(c(-2,-2,2,2),2)
out8 <- rep(c(-2,2,-2,2),2)+1+2*arm8
vext <- 2^-55
precise <- trial_moments(out8,arm8,base8,list(gamma=c(0,2),Vgamma=diag(c(vext,1))))
stopifnot(precise$V[5,5] == 2)
for (B in c(0,.3,1)) {
    w <- -1/(3+vext+B^2)
    oracle_se <- sqrt(2 + 2*w + w*w*(3+vext))
    supplied <- gls_fit(precise,method="fixed",B=B)
    near(c(supplied$estimate,supplied$se),c(2-w,oracle_se))
}
precise$V[5,5] <- 3
near(gls_fit(precise)$estimate,2.25)

coords <- c("treated","control","external")
z_named <- setNames(c(7,5,6),coords)
design_named <- cbind(treated=c(1,0,0),control=c(0,1,1))
rownames(design_named) <- coords
cov_named <- diag(c(1,4,1))
dimnames(cov_named) <- list(coords,coords)
f_named <- c(treated=1,control=-1)
b_named <- setNames(c(0,0,1),coords)
fit_named <- gls_fit(z_named,design_named,cov_named,f_named,b_named)
near(fit_named$estimate,1.2)
flip <- c(1L,3L,2L)
fails(gls_fit(z_named,design_named,cov_named[flip,flip],f_named,b_named))
fails(gls_fit(z_named,design_named,cov_named,rev(f_named),b_named))
fails(gls_fit(z_named,design_named,cov_named,f_named,b_named[flip]))
near(gls_fit(z_named[flip],design_named[flip,],cov_named[flip,flip],f_named,
             b_named[flip])$estimate,fit_named$estimate)

# An arm mean can fall between adjacent represented values at a large origin.
# Its within-arm variance and the trial-standardized prediction remain estimable.
K <- 2^54
arm8 <- rep(c(1,0),each=4)
base8 <- c(0,0,4,4,0,4,4,4)
out8 <- rep(c(-2,2,-2,2),2)+1+2*arm8
base_fit <- trial_moments(out8,arm8,base8,list(gamma=c(0,1),Vgamma=diag(c(0,1))))
shift_fit <- trial_moments(out8,arm8,K+base8,
                           list(gamma=c(-K,1),Vgamma=matrix(c(K^2,-K,-K,1),2)))
near(shift_fit$V,base_fit$V)
stopifnot(shift_fit$V[1,1] == 1, shift_fit$Z["external"] == mean(base8))
for (B in c(0,.5,5)) {
    ref <- gls_fit(base_fit,method="fixed",B=B)
    val <- gls_fit(shift_fit,method="fixed",B=B)
    near(c(val$estimate,val$se),c(ref$estimate,ref$se))
}
raw_y <- c(0,0,4,4,4,4,8,8)
ordinary <- gls_fit(trial_moments(raw_y,arm8),method="trial")
translated_y <- gls_fit(trial_moments(K+raw_y,arm8),method="trial")
near(c(translated_y$estimate,translated_y$se),c(ordinary$estimate,ordinary$se))

# A generic, non-diagonal joint covariance has the same rank-one update.
w <- function(H, V, f) {
    s <- solve(V, H)
    drop(s %*% solve(crossprod(H, s), f))
}
for (mom in list(stack, joint)) {
    aa <- w(mom$H, mom$V, mom$f)
    full <- gls_fit(mom)
    free <- gls_fit(mom, method="trial")
    near(full$weights, aa)
    near(free$estimate, gls_fit(internal, method="trial")$estimate)
    fixed <- gls_fit(mom, method="fixed", B=.5)
    ab <- w(mom$H, mom$V+tcrossprod(.5*mom$b), mom$f)
    near(fixed$weights, ab)
    near(fixed$se^2, crossprod(ab, mom$V %*% ab))
    near(full$estimate-free$estimate, full$full_external_coefficient*full$D)
    iv <- fixed_interval(fixed, B=.7)
    shift <- .7 * abs(sum(ab*mom$b)) / fixed$se
    near(pnorm(iv["critical"]-shift)-pnorm(-iv["critical"]-shift), .95)
}

# Intercept-only example. All methods use the treated-minus-control direction.
H <- rbind(c(1,0), c(0,1), c(0,1))
V <- diag(c(.04, .04, .01))
f <- c(1,-1)
b <- c(0,0,1)
mom <- list(Z=c(7,5,6), H=H, V=V, f=f, b=b)
near(gls_fit(mom)$estimate, 1.2)
near(gls_fit(mom, method="trial")$estimate, 2)
near(gls_fit(mom, method="fixed", B=.5)$estimate, 2-.04/.30)
near(gls_fit(mom, method="clip_gap", B=.5)$estimate, 2-.8*.5)
near(gls_fit(mom, method="clip_gap", B=0)$estimate, 1.2)
near(gls_fit(mom, method="clip_gap", B=1)$estimate, 2)
near(gls_fit(mom, method="reml")$estimate, 2-.8*.05)
near(gls_fit(mom, method="threshold_reml")$estimate, 2-.8*.05)
near(gls_fit(mom, method="l1", cutoff=1.345)$estimate,
     2-.8*sqrt(.05)*1.345)
near(fixed_interval(gls_fit(mom, method="trial"), B=100)["critical"], qnorm(.975))
fails(fixed_interval(gls_fit(mom, method="reml")))

# The full least-squares fit is precise even when the marginal fit is huge.
one <- matrix(c(1e-17,1e-17,1), ncol=1)
direct <- gls_fit(rep(1,3), one, diag(3), 1)
near(direct$weights/drop(one), rep(1,3))
near(c(direct$estimate, direct$se), c(1,1))

# In the three-mean stack, a very noisy concurrent control yields nearly
# full external weight. Small fixed allowances can still change the estimate.
noisy_sd <- 1.2e16
noisy <- diag(c(1,noisy_sd^2,1))
z_noisy <- c(1,noisy_sd/2,0)
for (m in c("full","fixed","reml","threshold_reml","l1","l1_eb","clip_gap")) {
    fit <- gls_fit(z_noisy, H, noisy, f, method=m)
    near(fit$estimate, 1)
    near(fit$full_se, sqrt(2))
}
full <- gls_fit(z_noisy, H, noisy, f)
near(full$weights[2]*noisy_sd^2, -1)
near(fixed_interval(full)["halfwidth"], qnorm(.975)*sqrt(2))
allowance <- 1e8
fixed <- gls_fit(z_noisy, H, noisy, f, method="fixed", B=allowance)
fraction <- (1+allowance^2)/(noisy_sd^2+1+allowance^2)
near(fixed$estimate, 1-fraction*z_noisy[2])
near(fixed$se, sqrt(1+(noisy_sd*fraction)^2+(1-fraction)^2))
near(gls_fit(z_noisy, H, noisy, f, method="clip_gap", B=.25)$estimate, .75)
near(gls_fit(z_noisy, H, noisy, f, method="l1", cutoff=.25)$estimate,
     1-z_noisy[2]/2)

# Correlation and very different measurement units preserve exact calibration.
correlation <- rbind(c(1,.23,-.16), c(.23,1,.44), c(-.16,.44,1))
for (scale in list(c(1,1,1e-16), c(1,1e-16,1))) {
    covariance <- outer(scale, scale)*correlation
    fit <- gls_fit(c(1,-.5,0), H, covariance, f)
    gap <- c(0,-1,1)
    trial <- c(1,-1,0)
    ext_weight <- -sum(trial*(covariance %*% gap))/sum(gap*(covariance %*% gap))
    near(crossprod(H, fit$weights), f)
    near(fit$external_coefficient, ext_weight)
    near(c(fit$trial_estimate, fit$D), c(1.5,.5))
    near(gls_fit(c(1,-.5,0), H, covariance, f, method="clip_gap", B=.15)$estimate,
         fit$estimate-ext_weight*.15)
}

# A baseline covariate makes the trial stack overidentified. The two arm
# covariate means still have a common mean when one arm is extremely precise.
H_cov <- rbind(c(1,0,0), c(0,1,0), c(1,0,0), c(0,0,1), c(0,0,1))
f_cov <- c(0,1,-1)
z_cov <- c(.4,1,.4,-.5,0)
for (st in c(1e-16,1e16)) {
    A <- matrix(0,4,4)
    A[1:2,1:2] <- matrix(c(1,.23*st,.23*st,st^2),2)
    A[3:4,3:4] <- matrix(c(1,.44,.44,1),2)
    gradient <- c(.2,0,.2,0)
    cross <- drop(A %*% gradient)
    V_cov <- rbind(cbind(A,cross), c(cross,1+sum(gradient*cross)))
    fit <- gls_fit(z_cov, H_cov, V_cov, f_cov)
    near(crossprod(H_cov, fit$weights), f_cov)
    # Only the two differences Z1-Z3 and Z5-Z4 can adjust Z2-Z4.
    N <- cbind(c(1,0,-1,0,0), c(0,0,0,-1,1))
    base <- c(0,1,0,-1,0)
    coefficients <- -solve(crossprod(N,V_cov %*% N), crossprod(N,V_cov %*% base))
    near(fit$estimate, 1.5+.5*coefficients[2])
    near(c(fit$trial_estimate, fit$D), c(1.5,.5))
}

# A finite external outcome can overflow an optional standardized diagnostic.
unscaled <- gls_fit(c(7,5,1e308), H, diag(rep(.01,3)), f, method="trial")
omit <- gls_fit(c(7,5), diag(2), diag(rep(.01,2)), f, b=c(0,0), method="trial")
near(c(unscaled$estimate, unscaled$se), c(omit$estimate, omit$se))
stopifnot(unscaled$weights[3] == 0, unscaled$D == 1e308, is.na(unscaled$T))

# Reordering independent measurements preserves the least-squares optimum,
# even when the first six rows form a nearly singular submatrix.
L <- diag(c(1,rep(1e-4,5)))
L[cbind(2:6,1:5)] <- 1
H_order <- rbind(L,diag(6))
z_order <- 1:12
f_order <- diag(6)[,6]
set.seed(7304)
orders <- c(list(1:12,c(7:12,1:6)), replicate(12,sample.int(12),simplify=FALSE))
for (direction in list(c(rep(0,11),1),sin(1:12))) {
    for (m in c("full","trial","fixed")) {
        design <- if (m == "trial") cbind(H_order,direction) else H_order
        contrast <- if (m == "trial") c(f_order,0) else f_order
        B <- if (m == "fixed") .7 else 0
        root <- chol(diag(12)+tcrossprod(B*direction))
        qr_fit <- qr(forwardsolve(t(root),design))
        expected <- drop(backsolve(root,qr.Q(qr_fit) %*%
            forwardsolve(t(qr.R(qr_fit)),contrast[qr_fit$pivot])))
        for (i in orders) {
            fit <- gls_fit(z_order[i],H_order[i,],diag(12),f_order,direction[i],
                           method=m,B=B)
            near(fit$weights, expected[i])
            near(c(fit$estimate,fit$se), c(sum(expected*z_order),sqrt(sum(expected^2))))
            if (m == "full") {
                # At the OLS minimum the weights lie in the column space.
                near(qr.resid(qr(H_order[i,]),fit$weights), numeric(12))
                near(fixed_interval(fit)["halfwidth"], qnorm(.975)*sqrt(sum(expected^2)))
            }
        }
    }
}

# A positive fixed bound is well-defined even when a free gap is difficult
# to distinguish from a combination of the model columns.
almost <- rowSums(H_order)
almost[12] <- almost[12]+1/4096
omega <- diag(12)+tcrossprod(.5*almost)
wh <- solve(omega,H_order)
expected <- drop(wh %*% solve(crossprod(H_order,wh),f_order))
for (i in orders) {
    fit <- gls_fit(z_order[i], H_order[i,], diag(12), f_order, almost[i],
                   method="fixed", B=.5)
    near(fit$weights, expected[i])
    near(fit$estimate, sum(expected*z_order))
    near(fit$se, sqrt(sum(expected^2)))
    near(fixed_interval(fit)["halfwidth"], 2.1815747529350142)
}

# Row units do not alter the whitened design. A common unidentified shift
# leaves a difference of means estimable and an individual mean unidentifiable.
h_units <- rbind(c(1,1), c(1,0), c(1,0))
units <- c(2e7,1,1)
plain <- gls_fit(1:3, h_units, diag(3), c(1,-1))
changed <- gls_fit((1:3)*units, h_units*units, diag(units^2), c(1,-1))
near(c(plain$estimate,plain$se),c(changed$estimate,changed$se))
invariant <- gls_fit(c(7,5),diag(2),diag(2),c(1,-1),rep(1,2),method="trial")
near(c(invariant$estimate,invariant$se,invariant$external_coefficient),c(2,sqrt(2),0))
stopifnot(is.na(invariant$D),is.na(invariant$T))
fails(gls_fit(c(7,5), diag(2), diag(2), c(1,0), rep(1,2), method="trial"))

# A singular external coordinate can remove a nuisance parameter while
# leaving the trial contrast estimable. The zero-variance limit is continuous.
for (v in c(1,1e-32,0)) for (i in list(1:2,2:1)) {
    fit <- gls_fit(c(7,5)[i],diag(2)[i,],diag(c(1,v))[i,i],c(1,0),
                   c(0,1)[i],method="trial")
    near(c(fit$estimate,fit$se),c(7,1))
    near(fit$weights,c(1,0)[i])
}
fails(gls_fit(c(7,5),diag(2),diag(c(1,0)),c(0,1),c(0,1),method="trial"))

# Here the third column equals the intercept plus twice the slope in the trial.
# The fitted intercept is estimable regardless of the choice of independent columns.
x0 <- -1:1
redundant <- cbind(1,x0,1+2*x0)
for (p in list(1:3,c(3,1,2))) {
    intercept <- c(1,0,1)[p]
    design <- redundant[,p]
    marginal <- gls_fit(5+2*x0,design,diag(3),intercept,rep(0,3),method="trial")
    near(c(marginal$estimate,marginal$se),c(5,1/sqrt(3)))
    joint <- rbind(design,c(0,0,1)[p])
    fit <- gls_fit(c(5+2*x0,100),joint,diag(c(1,1,1,0)),intercept,
                   c(0,0,0,1),method="trial")
    near(fit$weights,c(marginal$weights,0))
    fails(gls_fit(5+2*x0,design,diag(3),c(0,0,1)[p],rep(0,3),method="trial"))
}

# A common shift of both arm means changes neither the treatment contrast
# nor the residualized gap, including when borrowing is partly retained.
for (direction in list(c(0,0,1),c(.5,-.5,.75))) {
    for (base in list(c(1,0,0),c(1,0,.75))) {
        for (m in c("full","trial","fixed","reml","threshold_reml","l1","l1_eb","clip_gap")) {
            B <- if (m %in% c("fixed","clip_gap")) .5 else 0
            fit_shift <- function(z) gls_fit(z,H,diag(c(.01,.03,.06)),f,direction,method=m,B=B)
            centered <- fit_shift(base)
            for (offset in c(2^27,-1e15,1e15)) {
                shifted <- fit_shift(base+offset)
                fields <- c("estimate","trial_estimate","full_estimate","D","T","retained","se")
                # The empirical-Bayes retained rate is numerically optimized.
                near(unlist(shifted[fields]),unlist(centered[fields]),
                     tol=if (m == "l1_eb") 3e-8 else 1e-10)
                if (!is.null(centered$weights))
                    near(fixed_interval(shifted),fixed_interval(centered))
            }
        }
    }
}

# Nearly identical controls with equal variances have exactly equal weight.
for (p in c(40,48,52)) {
    v <- 1.2
    covar <- v*(1-2^-p)
    duplicate <- diag(c(1,v,v))
    duplicate[2,3] <- duplicate[3,2] <- covar
    fit <- gls_fit(c(7,5,5), H, duplicate, f)
    near(fit$external_coefficient, -.5)
    near(fit$gap_se/sqrt(2*(v-covar)), 1)
    near(gls_fit(c(7,5,5), H, duplicate, f, method="fixed",
                 B=sqrt(v-covar))$external_coefficient, -1/3)
}

# Adding an independent baseline to the same controls preserves the contrast.
v <- 1.2
cv <- v*(1-2^-52)
cross_cov <- matrix(0,4,2)
cross_cov[4,1] <- cv
duplicated_stack <- trial_moments(c(6,8,4,6), c(1,1,0,0), c(-1,1,-1,1),
    list(gamma=c(5,0),Vgamma=diag(c(v,1))),
    trial_cov=diag(c(1,1,1,v)), cross_cov=cross_cov)
s <- sqrt(2*(v-cv))
fit <- gls_fit(duplicated_stack)
near(fit$external_coefficient,-.5)
near(fit$gap_se/s,1)
near(gls_fit(duplicated_stack,method="fixed",B=s)$external_coefficient,-.25)

# Agreement of covariance entries and positive semidefiniteness are checked
# in each pair's own units even when another measurement has large variance.
mixed <- diag(c(1e12,.02,1e12,.02))
mixed[2,4] <- .02
fails(gls_fit(1:4, diag(4), mixed, rep(1,4)))
mixed[2,4] <- mixed[4,2] <- .01
near(gls_fit(1:4, diag(4), mixed, rep(1,4))$estimate, 10)
indefinite <- diag(c(1e12,.02,.02,.02))
indefinite[2:4,2:4] <- .02*(1.7*diag(3)-.7)
fails(trial_moments(yt, a=rep(c(1,0),each=4), h=xt, trial_cov=indefinite))

# Independent quadrature of the normal-Laplace marginal and endpoint rule.
tval <- gls_fit(mom)$T
dens <- function(c)
    integrate(function(u) dnorm(tval-u)*c*exp(-c*abs(u))/2,
              -Inf, Inf, rel.tol=1e-10)$value
rate <- optimize(dens, c(.05,1), maximum=TRUE, tol=1e-9)$maximum
near(gls_fit(mom, method="l1_eb")$retained, rate, 2e-6)
for (tval in c(-1e8, 1e8)) {
    mom$Z[3] <- 5+sqrt(.05)*tval
    near(tval*gls_fit(mom, method="l1_eb")$retained, 1, 1e-6)
}

# Invalid rank and source covariances fail explicitly. A singular external
# coordinate does not prevent fitting a nonsingular randomized comparison.
singular <- diag(c(.04, .04, 0))
near(gls_fit(c(7,5,6), H, singular, f, method="trial")$estimate, 2)
fails(gls_fit(c(7,5,6), H, singular, f))
fails(external_regression(y, cbind(x,x)))
fails(external_regression(y, x, c(0, pi[-1])))
fails(trial_moments(yt, a, xt, E, cross_cov=matrix(1e5, 4, 2)))
fails(gls_fit(mom$Z, H, V, f, b=H[,1], method="reml"))
near(gls_fit(mom$Z, H, V, f, b=H[,1], method="fixed", B=.5)$estimate,
     gls_fit(mom)$estimate, 1e-8)

# The trial rule excludes the external measurement at every precision.
for (v in c(1e-12, 1e-22)) {
    precise <- diag(c(1,1,v))
    z <- c(7,5,1e12)
    internal <- gls_fit(z, H, precise, f, method="trial")
    near(internal$estimate, 2)
    stopifnot(internal$weights[3] == 0)
    near(internal$se, sqrt(2))
    near(gls_fit(z, H, precise, f, method="reml")$estimate, 2, 1e-10)
    ordinary <- c(7, 5, 8)
    ext_fraction <- 1/(1+v+.5^2)
    near(gls_fit(ordinary, H, precise, f, method="fixed", B=.5)$estimate,
         2-3*ext_fraction)
    near(gls_fit(ordinary, H, precise, f, method="reml")$estimate, 2-1/3)
}

# An intercept fitted to constant external outcomes can have either exactly
# zero or roundoff-level sandwich variance. The randomized comparison is identical.
y <- c(2,4,3,6,4,8)
a <- c(0,0,0,1,1,1)
constant <- external_regression(rep(5,3))
included <- gls_fit(trial_moments(y,a,external=constant), method="trial")
omitted <- gls_fit(trial_moments(y,a), method="trial")
near(included$estimate, omitted$estimate)
near(included$se, omitted$se)
stopifnot(included$weights[3] == 0)

# More than 46,340 records per arm exceed a 32-bit integer squared.
n <- 50000L
for (divisor in c("empirical", "unbiased")) {
    large <- trial_moments(rep(c(-1,1), n), rep(c(0,1), each=n),
                           arm_divisor=divisor)
    near(diag(large$V), rep(1/(n - (divisor == "unbiased")), 2))
}

# A gap exactly parallel to the fitted mean has the same bias in every
# calibrated estimate. A large allowance still permits the usual mean.
same <- gls_fit(c(1,2,3), matrix(1,3,1), diag(3), 1, rep(1,3),
                method="fixed", B=1e12)
near(same$weights, rep(1/3,3))
near(same$external_coefficient, 1)

# A resolvable small departure can matter at a correspondingly large B.
b_near <- c(1,1,1+1e-11)
near_fit <- gls_fit(c(1,2,3), matrix(1,3,1), diag(3), 1, b_near,
                    method="fixed", B=1e11)
db <- b_near[3] - 1
res <- db*c(-1,-1,2)/3
oracle <- rep(1/3,3) - mean(b_near)*res/(1e-22 + sum(res^2))
near(near_fit$weights, oracle, 1e-12)
