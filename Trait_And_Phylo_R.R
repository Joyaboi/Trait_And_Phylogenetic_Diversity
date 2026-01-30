library(tidyverse)
####Species Diversity####
#######################
##Species communities##
#######################
dat.all <- read.csv("PaciFlora/PaciFlora/Species_list_full_2905.csv",sep=";")
dat.all <- dat.all[-which(is.na(dat.all$species)),]
dat.all <- dat.all[-which(is.na(dat.all$island)),]
dat.soc <- dat.all[which(dat.all$islandgroup=="Society"),]
length(unique(dat.soc$island))
dat.soc.red <- dat.soc[,c("species","island")]
dat.soc.red$presence <- 1
##reshape - pivot matrix
dat.soc.pa <- dat.soc.red %>%
  pivot_wider(names_from=species,values_from=c(presence))
list0 <- as.list(rep(0,ncol(dat.soc.pa)))
names(list0) <- names(dat.soc.pa)
dat.soc.pa <- as.data.frame(dat.soc.pa %>% replace_na(list0))
row.names(dat.soc.pa) <- dat.soc.pa$island
dat.soc.pa <- dat.soc.pa[,-1]
dat.soc.pa <- dat.soc.pa[order(row.names(dat.soc.pa)),] ##ordering rows alphabetically

#Compute gamma diversity and alpha diversity

##Gamma
gamma.soc <- ncol(dat.soc.pa)
##Alpha
alpha.soc <- rowSums(dat.soc.pa)
alpha.soc.mean <- mean(alpha.soc)
#Alpha to Gamma Ratio
alpha.soc.ratio <- alpha.soc/gamma.soc
alpha.soc.mean.ratio <- alpha.soc.mean/gamma.soc

#Compute beta diversity

##Simpson Beta
install.packages("betapart")
library(betapart)
beta.soc1 <- beta.pair(dat.soc.pa)
##Williams Beta
install.packages("BAT")
library(BAT)
beta.soc2 <- beta(dat.soc.pa,func = "sorensen")

#Plot Beta Diversity
plot(beta.soc1$beta.sor,beta.soc2$Btotal,xlim=c(0,1),ylim=c(0,1))
lines(c(0,1),c(0,1),col="red")
plot(beta.soc1$beta.sim,beta.soc2$Brepl,xlim=c(0,1),ylim=c(0,1))
lines(c(0,1),c(0,1),col="red")

####Trait Diversity
install.packages("TR8")
library(TR8)

#Extract info on seed mass and plant height
names.spp.soc <- unique(dat.soc$species)
Soc.sp.tr8 <- tr8(species_list = names.spp.soc,
                  download_list=c("seed_mas_cal","seed_mass","seed_wght","SeedMass","Height","h_max","max_height_cal"),allow_persistent=FALSE)
View(Soc.sp.tr8@results)

#Average values for traits
library(stringi)
traits <- Soc.sp.tr8@results
traits$h_max <- as.numeric(stri_extract_first_regex(traits$h_max, "[0-9]+"))
traits$seed_wght <- as.numeric(stri_extract_first_regex(traits$seed_wght, "[0-9]+"))
# traits$Height <- as.numeric(stri_extract_first_regex(traits$Height, "[0-9]+"))
traits$SeedMass <- as.numeric(stri_extract_first_regex(traits$SeedMass, "[0-9]+"))
View(traits)

#Compute means for each trait
traits.mean <- data.frame(height=numeric(nrow(traits)),seed.mass=numeric(nrow(traits)))
row.names(traits.mean) <- row.names(traits)
traits.mean$height <- traits$h_max# apply(traits[,c(1,4)],1,mean,na.rm=TRUE)
traits.mean$seed.mass <- apply(traits[,c(2,3,4)],1,mean,na.rm=TRUE)

#Remove all columns with no data
traits.mean <- traits.mean[-which(is.na(traits.mean$height) |
                                    is.na(traits.mean$seed.mass)),]

#Change 0 seedmass to 0.1
traits.mean[which(traits.mean==0,arr.ind = TRUE)] <- 0.01

#Remove species with no data
dat.soc.pa.trait <- dat.soc.pa[,which(colnames(dat.soc.pa) %in%
                                        row.names(traits.mean))]

#Remove island with little data
dat.soc.pa.trait <- dat.soc.pa[,which(colnames(dat.soc.pa) %in%
                                        row.names(traits.mean))]

#Plot traits
plot(traits.mean)

#Unskew data from tiny species
traits.mean$seed.mass <- log(traits.mean$seed.mass)
plot(traits.mean)

####Convex Hull Method####
Soc.hull <- hull.build(comm = dat.soc.pa.trait, trait = traits.mean)
gamma.trait <- hull.gamma(comm = Soc.hull)
alpha.trait <- hull.alpha(comm = Soc.hull)
alpha.trait.ratio <- alpha.trait/gamma.trait
alpha.trait.mean <- mean(alpha.trait)
alpha.trait.mean.ratio <- alpha.trait.mean/gamma.trait
beta.trait <- hull.beta(comm = Soc.hull)
                        
#Compare taxonomic and trait alpha diversity
library(ggplot2)
library(ggrepel)

dat <-
  data.frame(island=names(alpha.trait.ratio),alpha.tax=alpha.soc.ratio
             [which(names(alpha.soc.ratio) %in%
                      names(alpha.trait.ratio))],alpha.trait=alpha.trait.ratio)
ggplot(dat,aes(alpha.tax,alpha.trait,label=island))+
  geom_point()+
  geom_text_repel()+
  geom_abline(intercept=0,slope=1,color="red")+
  xlim(0,1)+
  ylim(0,1)

#Compare using Pearson and Spearman Rank Correlation Indices
cor(dat$alpha.tax,dat$alpha.trait,method="pearson")
cor(dat$alpha.tax,dat$alpha.trait,method="spearman")

#Compare taxonomic and trait beta diversity
beta.soc2.temp <- lapply(beta.soc2,as.matrix)
beta.soc2.red <- list()
beta.soc2.red$Btotal <-
  c(as.dist(beta.soc2.temp$Btotal[which(row.names(beta.soc2.temp$Btotal) %in%names(beta.trait$Btotal)),which(colnames(beta.soc2.temp$Btotal) %in%names(beta.trait$Btotal))]))
beta.soc2.red$Brepl <- c(as.dist(beta.soc2.temp$Brepl[which(row.names(beta.soc2.temp$Brepl) %in% names(beta.trait$Brepl)),which(colnames(beta.soc2.temp$Brepl) %in% names(beta.trait$Brepl))]))
beta.soc2.red$Brich <-c(as.dist(beta.soc2.temp$Brich[which(row.names(beta.soc2.temp$Brich)%in% names(beta.trait$Brich)),which(colnames(beta.soc2.temp$Brich)%in% names(beta.trait$Brich))]))

#plot them against each other
par(mfrow=c(1,2))
plot(beta.soc2.red$Btotal,c(beta.trait$Btotal),xlim=c(0,1),ylim=c(0,
                                                                  1))
lines(c(0,1),c(0,1),col="red")
plot(beta.soc2.red$Brepl,c(beta.trait$Brepl),xlim=c(0,1),ylim=c(0,1)
)
lines(c(0,1),c(0,1),col="red")

#Compute Correlations
cor(beta.soc2.red$Btotal,c(beta.trait$Btotal),method="pearson")
cor(beta.soc2.red$Btotal,c(beta.trait$Btotal),method="spearman")
cor(beta.soc2.red$Brepl,c(beta.trait$Brepl),method="pearson")
cor(beta.soc2.red$Brepl,c(beta.trait$Brepl),method="spearman")

####Dendrogram (tree-based) Method####

trait.dist <- gower(traits.mean)
trait.tree1 <- BAT::tree.build(distance = trait.dist,func="nj")
##try different algorithms
trait.tree2 <- BAT::tree.build(distance = trait.dist, func="upgma")
##try different algorithms

par(mfrow=c(1,2))
plot(trait.tree1)
plot(trait.tree2)


#Differences in gamma, alpha, and beta diversity
gamma.dend1 <- gamma(comm=dat.soc.pa.trait,tree=trait.tree1)
alpha.dend1 <- alpha(comm=dat.soc.pa.trait,tree=trait.tree1)
9
alpha.dend.ratio1 <- alpha.dend1/c(gamma.dend1)
alpha.dend.mean.1 <- mean(alpha.dend1)
alpha.dend.mean.ratio1 <- alpha.dend.mean.1/gamma.dend1
beta.dend1 <- beta(comm=dat.soc.pa.trait,tree=trait.tree1)
gamma.dend2 <- gamma(comm=dat.soc.pa.trait,tree=trait.tree2)
alpha.dend2 <- alpha(comm=dat.soc.pa.trait,tree=trait.tree2)
alpha.dend.ratio2 <- alpha.dend2/c(gamma.dend2)
alpha.dend.mean.2 <- mean(alpha.dend2)
alpha.dend.mean.ratio2 <- alpha.dend.mean.2/gamma.dend2
beta.dend2 <- beta(comm=dat.soc.pa.trait,tree=trait.tree2)
par(mfrow=c(1,2))
plot(c(beta.dend1$Btotal),c(beta.dend2$Btotal),xlim=c(0,1),ylim=c(0,
                                                                  1))
lines(c(0,1),c(0,1),col="red")
plot(c(beta.dend1$Brepl),c(beta.dend2$Brepl),xlim=c(0,1),ylim=c(0,1)
)
lines(c(0,1),c(0,1),col="red")

#compare alpha diversity indices
dat <- data.frame(island=names(alpha.trait.ratio),alpha.tax=alpha.soc.ratio
             [which(names(alpha.soc.ratio) %in%names(alpha.trait.ratio))],alpha.trait1=c(alpha.dend.ratio1),alpha.trait2=c(alpha.dend.ratio2))
ggplot(dat,aes(alpha.tax,alpha.trait1,label=island))+
  geom_point()+
  geom_text_repel()+
  geom_abline(intercept=0,slope=1,color="red")+
  xlim(0,1)+
  ylim(0,1)
cor(dat$alpha.tax,dat$alpha.trait1,method="pearson")
cor(dat$alpha.tax,dat$alpha.trait1,method="spearman")
ggplot(dat,aes(alpha.tax,alpha.trait2,label=island))+
  geom_point()+
  geom_text_repel()+
  geom_abline(intercept=0,slope=1,color="red")+
  xlim(0,1)+
  ylim(0,1)
cor(dat$alpha.tax,dat$alpha.trait2,method="pearson")
cor(dat$alpha.tax,dat$alpha.trait2,method="spearman")
10
ggplot(dat,aes(alpha.trait1,alpha.trait2,label=island))+
  geom_point()+
  geom_text_repel()+
  geom_abline(intercept=0,slope=1,color="red")+
  xlim(0,1)+
  ylim(0,1)
cor(dat$alpha.trait1,dat$alpha.trait2,method="pearson")
cor(dat$alpha.trait1,dat$alpha.trait2,method="spearman")

#Compare beta diversity indices
plot(beta.soc2.red$Btotal,c(beta.dend1$Btotal),xlim=c(0,1),ylim=c(0,
                                                                  1))
lines(c(0,1),c(0,1),col="red")
plot(beta.soc2.red$Brepl,c(beta.dend1$Brepl),xlim=c(0,1),ylim=c(0,1)
)
lines(c(0,1),c(0,1),col="red")
plot(beta.soc2.red$Btotal,c(beta.dend2$Btotal),xlim=c(0,1),ylim=c(0,
                                                                  1))
lines(c(0,1),c(0,1),col="red")
plot(beta.soc2.red$Brepl,c(beta.dend2$Brepl),xlim=c(0,1),ylim=c(0,1)
)
lines(c(0,1),c(0,1),col="red")
plot(c(beta.trait$Btotal),c(beta.dend1$Btotal),xlim=c(0,1),ylim=c(0,
                                                                  1))
lines(c(0,1),c(0,1),col="red")
plot(c(beta.trait$Brepl),c(beta.dend1$Brepl),xlim=c(0,1),ylim=c(0,1)
)
lines(c(0,1),c(0,1),col="red")
plot(c(beta.trait$Btotal),c(beta.dend2$Btotal),xlim=c(0,1),ylim=c(0,
                                                                  1))
lines(c(0,1),c(0,1),col="red")
plot(c(beta.trait$Brepl),c(beta.dend2$Brepl),xlim=c(0,1),ylim=c(0,1)
)
lines(c(0,1),c(0,1),col="red")

####Phylogenetic Diversity#### 
#install ggtree
install.packages("BiocManager")
library(BiocManager)
BiocManager::install("ggtree")
library(ggtree)
library(ape)
PaciFlora.tree <- read.tree("PaciFlora/PaciFlora/Smith_Brown_plus_Wohlwend_tree.tre")

#Keep only species present in the Society Archipelago
names.spp.soc <- unique(sub(" ", "_", dat.soc$species)) ##speciesnames need an underscore instead of a space in the tree
Soc.tree <- keep.tip(PaciFlora.tree,tip=which(PaciFlora.tree$tip.label %in%names.spp.soc))

#Plot the tree
ggtree(Soc.tree,layout="circular")# + geom_tiplab(color='firebrick')
## the geom_tiplab() function adds the species names, but it is norreally readable for that amount of species