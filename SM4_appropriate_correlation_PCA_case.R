# Reproduce Supplementary Material SM3 numerical outputs (base R only)
Rcase <- matrix(c(
  1, .778, .082, .465,
  .778, 1, .598, .834,
  .082, .598, 1, .825,
  .465, .834, .825, 1
), nrow=4, byrow=TRUE)
E <- eigen(Rcase, symmetric=TRUE)
lam <- E$values; Q <- E$vectors
for (k in seq_along(lam)) if (sum(Q[,k]) < 0) Q[,k] <- -Q[,k]
G <- sweep(Q, 2, sqrt(lam), `*`)
variables <- c('Height','Leaf area','Chlorophyll','Biomass')
coord <- data.frame(variable=variables, PC1=G[,1], PC2=G[,2])
coord$projected_length <- sqrt(coord$PC1^2 + coord$PC2^2)
coord$squared_length <- coord$projected_length^2
pairs <- combn(1:4, 2)
diag <- do.call(rbind, lapply(seq_len(ncol(pairs)), function(k){
 i <- pairs[1,k]; j <- pairs[2,k]
 u <- G[i,1:2]; v <- G[j,1:2]
 ip <- sum(u*v); cc <- ip/(sqrt(sum(u^2))*sqrt(sum(v^2)))
 data.frame(variable_1=variables[i], variable_2=variables[j], target_r=Rcase[i,j],
            projected_inner_product=ip, angle_deg=acos(max(-1,min(1,cc)))*180/pi,
            absolute_error=abs(ip-Rcase[i,j]))
}))
eig <- data.frame(PC=paste0('PC',1:4), eigenvalue=lam,
                  inertia_percent=100*lam/sum(lam),
                  cumulative_percent=100*cumsum(lam)/sum(lam),
                  gap_to_next=c(diff(lam)*-1, NA))
write.csv(eig,'SM4_eigenvalues.csv',row.names=FALSE)
write.csv(coord,'SM4_PC1_PC2_coordinates.csv',row.names=FALSE)
write.csv(diag,'SM4_projected_diagnostics.csv',row.names=FALSE)
