# =============================================================================
# Northern leopard frog occupancy analysis — model-fitting code
#
# Requirements
#   R packages: tidyverse, jagsUI, tidybayes, MCMCvis, reshape2, HDInterval,
#               cowplot
#   JAGS (https://mcmc-jags.sourceforge.io/) must be installed separately.
#
# Paths
#   All paths are relative: run this script from the folder holding the
#   deposited files (data CSVs and model .txt files in the same directory).
#
# Notes on the archived data
#   The two CSVs are the post-processing versions of the analysis inputs, so
#   the record filtering and source reconciliation that produced them has
#   already been applied and those steps are not repeated here. Derived fields
#   yslobs, jday and jday.s are also already present; the two lines that
#   computed jday from Surv_Date are omitted because Surv_Date is archived as
#   text, and the columns are read directly instead.
#
#
# =============================================================================


# -----------------------------------------------------------------------------
# 1. Libraries
# -----------------------------------------------------------------------------

library(tidyverse)
library(jagsUI)
library(tidybayes)
library(MCMCvis)


# -----------------------------------------------------------------------------
# 2. Data loading and preparation
#
#    NLF  = repeated controlled data testing for historical v. Control effects
#    NLF2 = Single or multi-visit data collected from broad area, represents
#           wide assessment of habitat suitability.
# -----------------------------------------------------------------------------

NLF <- read_csv("HistoricalData_no location.csv")
NLF2 <- read_csv("RangewideData_no location.csv")

# Define eDNA and VES y observations
y1 <- NLF[,2:5]                     # original code: NLF[,3:6]
y2 <- NLF[,6]                       # original code: NLF[,7]
y3 <- NLF2$NLF_detect
bf1 <- NLF[,7:10]                   # original code: NLF[,8:11]
bf2 <- NLF[,11]                     # original code: NLF[,12]
bf3 <- NLF2$Bullfrog_detect
# Define Continuous effort for both methods from NLF, not present for NLF2
volume <- NLF[,12:15] / 1000 # transformed to L      # original code: NLF[,13:16]
volume <- (volume - mean(reshape2::melt(volume)[,2],na.rm=T)) / sd(reshape2::melt(volume)[,2],na.rm=T)
inhib <- NLF[,c("Inhibition_1","Inhibition_2","Inhibition_3","Inhibition_4")]
#inhib <- #(volume - mean(reshape2::melt(inhib)[,2],na.rm=T)) / sd(reshape2::melt(inhib)[,2],na.rm=T)
perim <- data.frame(NLF[,17])       # original code: NLF[,18]
perim <- (perim$Perimeter_m - mean(perim$Perimeter_m,na.rm=T)) / sd(perim$Perimeter_m,na.rm=T)
# Define binary effort for both methods; i.e. was effort deployed, assumed present for all NLF2 records
s1 <- apply(!is.na(y1),c(1,2),as.numeric)
s2 <- apply(!is.na(y2),c(1,2),as.numeric)
s3 <- apply(!is.na(bf1),c(1,2),as.numeric)
s4 <- apply(!is.na(bf2),c(1,2),as.numeric)
NLF$yslobs <- NLF$year - NLF$Year.of.Last.NLF.Record_New

NLF$jday.s <- (NLF$jday - attributes(scale(c(NLF$jday,NLF2$jday)))[[2]]) / attributes(scale(c(NLF$jday,NLF2$jday)))[[3]]
NLF2$jday.s <- (NLF2$jday - attributes(scale(c(NLF$jday,NLF2$jday)))[[2]]) / attributes(scale(c(NLF$jday,NLF2$jday)))[[3]]
# Define Xcovs: Refine this.
Xcovs <- NLF[,c("Elev_m_EPQS",
                "Control_Historical",
                "yslobs",
                "Lentic_Lotic2",
                "Waterbody.type",
                "EcoregionL2",
                "SPI_Diff_Scaled",
                "LandUse2023_Developed"
                )]
# Set control to 0 and historical to 1
Xcovs$Control_Historical <- as.numeric(factor(Xcovs$Control_Historical)) - 1
# Set lentic = 0
Xcovs$Lentic_Lotic2 <- as.numeric(factor(Xcovs$Lentic_Lotic2)) - 1
# Test correlations
# Not currently needed as almost all vars are categorical
# Scale all covars that are shared between y1/y2 and y3, to integrate
# scale(c(Xcovs$Elev_m_EPQS,NLF2$Elev_m_EPQS))
# Center = attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]
# Scale = 529.73
# Currently the data pulls scaledSPI, so we assume that is a shared scale for all data
Xcovs$Elev_m_EPQS <- (Xcovs$Elev_m_EPQS - attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]]
# Scale using only NLF data, as yslobs is not relevant for NLF2 data
Xcovs$yslobs <- scale(Xcovs$yslobs)
# scale(c(Xcovs$LandUseChange_ToDeveloped,NLF2$LandUseChange_ToDeveloped))
# Scale= 0.146
# Center= 0.064
Xcovs$LandUse2023_Developed <- (Xcovs$LandUse2023_Developed - attributes(scale(c(NLF$LandUse2023_Developed,NLF2$LandUse2023_Developed)))[[2]]) / attributes(scale(c(NLF$LandUse2023_Developed,NLF2$LandUse2023_Developed)))[[3]]
Xcovs$LandUse2023_Developed[is.na(Xcovs$LandUse2023_Developed)] <- 0
# Define data for NLF2 covs
Xcovs2 <- NLF2[,c("Elev_m_EPQS",
                "EcoregionL2",
                "SPI_Diff_Scaled",
                "LandUse2023_Developed"
                )]
Xcovs2$Elev_m_EPQS <- (Xcovs2$Elev_m_EPQS - attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]]

Xcovs2$LandUse2023_Developed <- (Xcovs2$LandUse2023_Developed - attributes(scale(c(NLF$LandUse2023_Developed,NLF2$LandUse2023_Developed)))[[2]]) / attributes(scale(c(NLF$LandUse2023_Developed,NLF2$LandUse2023_Developed)))[[3]]

Xcovs2$LandUse2023_Developed[is.na(Xcovs2$LandUse2023_Developed)] <- 0

volume[is.na(volume)] <- 0
inhib[is.na(inhib)] <- 0
perim[is.na(perim)] <- 0

# Save levels of ecoreg
ecoregions <- levels((factor(c(Xcovs$EcoregionL2,Xcovs2$EcoregionL2))))


# -----------------------------------------------------------------------------
# 3. Historical model
#
#    Fit to the historical/control eDNA + VES data only.
#    Model code: HistoricalOccupancyModel.txt
# -----------------------------------------------------------------------------

jdata <- list(y1 = as.matrix(y1),
              y2 = y2$NLF_detect_VES,
              bf1 = bf1,
              bf2 = bf2$Bullfrog_detect_VES,
              Xcov = Xcovs[,c(1,7:8)],
              ncovs = 3,
              reg = as.numeric(factor(c(Xcovs$EcoregionL2,Xcovs2$EcoregionL2)))[1:244],
              nreg = length(ecoregions),
              years = Xcovs$yslobs[,1],
              hist = Xcovs$Control_Historical,
              ndatasets = max(as.numeric(factor(NLF$Data.Source))),
              nsites = dim(y1)[1],
              nsamples = dim(y1)[2],
              volume = volume,
              inhib = inhib,
              perim = perim,
              RACA = NLF$RACA_Invade,
              ef1 = s1,
              ef2 = s2[,1],
              ef3 = s3,
              ef4 = s4[,1],
              jday = NLF$jday.s,
              dataset = as.numeric(factor(NLF$Data.Source)),
              years2 = c(c(1:150) - attributes(Xcovs$yslobs)[2][[1]])/attributes(Xcovs$yslobs)[3][[1]],
              ryear = as.numeric(factor(NLF$year)),
              ny = max(as.numeric(factor(NLF$year))),
              lentic = as.numeric(NLF$Lentic_Lotic2 == "lentic")
              )

zst <- apply(jdata$y1, c(1), max,na.rm=T) # Observed occurrence as inits for z
zst[is.infinite(zst)] <- NA
zst <- as.numeric(rowSums(cbind(zst,jdata$y2),na.rm=T)>0)
bst <- apply(jdata$bf1, c(1), max,na.rm=T) # Observed occurrence as inits for z
bst[is.infinite(bst)] <- NA
bst <- as.numeric(rowSums(cbind(bst,jdata$bf2),na.rm=T)>0)

inits <- function(){ list(z = zst,
                          z_bf = bst)}
mod1 <- jags(data = jdata,
             inits = inits,
             model.file = "HistoricalOccupancyModel.txt",
             parameters.to.save = c("BP","sd.year","bf.sd.year",
                                    "a0","a1","a2","a3",
                                    "b0","b","b1","b2","b3","b4","b5",
                                    "f0","f","f1","f2","f3","f5",
                                    "g0","g1","g2","g3",
                                    "sd.e1","sd.e2","predy","psi2","psi_bf"),
             n.chains = 6,n.adapt = 1000,n.iter = 10000,
             n.burnin = 5000,n.thin = 10,parallel = T
             )
saveRDS(mod1,file = "mod1.RData")

MCMCsummary(mod1,excl = c("predy","psi2","psi_bf"),round=2)

# Mean Occ diff between Hist/non-hist
mod1 %>% spread_draws(psi2[site]) %>% mutate(hist = jdata$hist[site]) %>% group_by(hist) %>% summarise(mean = mean(plogis(psi2)),LCI = HDInterval::hdi(plogis(psi2))[1],UCI = HDInterval::hdi(plogis(psi2))[2]) %>% round(3)
# Mean Occ diff between Hist/non-hist
mod1 %>% spread_draws(psi_bf[site]) %>% mutate(hist = jdata$hist[site]) %>% group_by(hist) %>% summarise(mean = mean(plogis(psi_bf)),LCI = HDInterval::hdi(plogis(psi_bf))[1],UCI = HDInterval::hdi(plogis(psi_bf))[2]) %>% round(3)
# Log-odds
mod1 %>%
  spread_draws(b[cov]) %>%
  ggplot(aes(y = b, x = names(Xcovs[,c(1,7,8)])[cov])) +
  stat_halfeye() +
  ylab("log-odds")
# Bullfrog-invasion terms
mod1 %>%
  spread_draws(b4[int]) %>%
  ggplot(aes(y = b4, x = factor(int))) +
  stat_halfeye() +
  ylab("log-odds")

# Posterior second-stage model on years-since
post_sp <- matrix(NA,nrow = 1000,ncol = 2)
ssamp <- sample(1:3000,1000)
for(i in 1:1000){
  post_sp[i,] <- coef(glm(t(mod1$sims.list$psi2)[!is.na(Xcovs$yslobs),ssamp[i]]~Xcovs$yslobs[!is.na(Xcovs$yslobs)]))
}
mean(post_sp[,2])
HDInterval::hdi(post_sp[,2])


# -----------------------------------------------------------------------------
# 4. Range-wide model
#
#    Fit jointly to the historical/control data (section 3) and the compiled
#    range-wide presence-absence records.
#    Model code: RangewideOccupancyModel.txt
#
#    Detection for each range-wide record is modeled across the Nv visual
#    encounter surveys it summarizes, 1 - (1 - p)^Nv, so p is per survey.
#    The model has no year random effect (each range-wide site was surveyed in
#    a single year) and uses weakly informative priors: normal(0, SD 1.5) on
#    all regression coefficients and half-normal(0, 2.5) on the data-source
#    detection SDs (sd.e).
# -----------------------------------------------------------------------------

jdata2 <- c(jdata,
               list(nsites2 = length(NLF2$Bullfrog_detect),
               bf3 = NLF2$Bullfrog_detect,
               y3 = NLF2$NLF_detect,
               Nv = NLF2$nvisits,
               RACA2 = NLF2$RACA_Invade,
               nreg2 = length(ecoregions),
               reg2 = as.numeric(factor(c(Xcovs$EcoregionL2,Xcovs2$EcoregionL2)))[-c(1:244)],
               Xcov2 = as.matrix(Xcovs2[,c(1,3:4)]),
               jday2 = NLF2$jday.s,
               datasource = as.numeric(factor(NLF2$Data.Source)),
               nsources = length(unique(NLF2$Data.Source))
               )
            )

zst2 <- jdata2$y3 # Observed occurrence as inits for z
zst2[is.infinite(zst2)] <- NA
bst2 <- jdata2$bf3 # Observed occurrence as inits for z
bst2[is.infinite(bst2)] <- NA

inits2 <- function(){ list(z = zst,
                          z_bf = bst,
                          z2 = zst2,
                          z_bf2 = bst2)}

mod2 <- jags(data = jdata2,
             inits = inits2,
             model.file = "RangewideOccupancyModel.txt",
             parameters.to.save = c("BP",
                                    "a0","a1","a2","a4",
                                    "b0","b","b1","b2","b3","b4",
                                    "f0","f","f1","f2","f3",
                                    "g0","g1","g2","g4",
                                    "sd.e","er","mu.er","psi2","deviance"
             ),
             n.chains = 6,n.adapt = 1000,n.iter = 30000,
             n.burnin = 15000,n.thin = 5,parallel = T
             )

saveRDS(mod2,file = "mod2.rds")

MCMCsummary(mod2,excl = c("psi2","er"),round=2)


# -----------------------------------------------------------------------------
# 5. Figures
#
#    Covariate response curves, ecoregion and bullfrog-interaction summaries
#    (mod2), the years-since-last-observation curve (mod1), and the detection
#    curves for day-of-year (mod2), perimeter searched and eDNA inhibition
#    (mod1). Each panel is written to a .png in the working directory.
# -----------------------------------------------------------------------------

# Together
rbind(mod2 %>%
          spread_draws(b0,b2, b[cov],f0,f2, f[cov],ndraws = 500) %>%
          filter(cov == 1) %>%
          expand_grid(val = seq(min(c(Xcovs$Elev_m_EPQS,Xcovs2$Elev_m_EPQS)),
                                max(c(Xcovs$Elev_m_EPQS,Xcovs2$Elev_m_EPQS)),0.2)) %>%
          mutate(psi1 = plogis(b0 + b * val),
                 psi2 = plogis(f0 + f * val)
          ) %>% pivot_longer(cols = c(psi1,psi2),
                             names_to = "Species",
                             values_to = "psi") %>%
          mutate(cov = "Elevation (m)",
                 val = val * attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]] + attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) %>%
          select(cov,val,Species,psi),
      mod2 %>%
          spread_draws(b0,b2, b[cov],f0,f2, f[cov],ndraws = 500) %>%
          filter(cov == 2) %>%
          expand_grid(val = seq(min(c(Xcovs$SPI_Diff_Scaled,Xcovs2$SPI_Diff_Scaled)),
                                max(c(Xcovs$SPI_Diff_Scaled,Xcovs2$SPI_Diff_Scaled)),0.1)) %>%
          mutate(psi1 = plogis(b0 + b * val),
                 psi2 = plogis(f0 + f * val)
          ) %>% pivot_longer(cols = c(psi1,psi2),
                             names_to = "Species",
                             values_to = "psi") %>% mutate(cov = "Change in SPI") %>%
          select(cov,val,Species,psi),
      mod2 %>%
          spread_draws(b0,b2,b[cov],f0,f2,f[cov],ndraws = 500) %>%
          filter(cov == 3) %>%
          expand_grid(val = seq(min(c(Xcovs$LandUse2023_Developed,Xcovs2$LandUse2023_Developed)),
                                max(c(Xcovs$LandUse2023_Developed,Xcovs2$LandUse2023_Developed)),0.2)) %>%
          mutate(psi1 = plogis(b0 + b * val),
                 psi2 = plogis(f0 + f * val)
          ) %>% pivot_longer(cols = c(psi1,psi2),
                             names_to = "Species",
                             values_to = "psi") %>%
          mutate(cov = "Developed Land 2023",
                 val = val*attributes(scale(c(NLF$LandUse2023_Developed,NLF2$LandUse2023_Developed)))[[3]] + attributes(scale(c(NLF$LandUse2023_Developed,NLF2$LandUse2023_Developed)))[[2]]) %>%
          select(cov,val,Species,psi)
) %>%
    ggplot(aes(x = val, y = psi)) +
    stat_lineribbon(aes(fill = factor(Species,labels = c("Northern Leopard Frog","American Bullfrog")),alpha = after_stat(.width)),.width = c(0.50,0.95),point_interval = "median_qi") +
    facet_grid(~cov,scales = "free_x") +
    ylab("Occupancy Probability") + xlab("") +
    scale_fill_manual(values = c("#019e72","#d65e00")) +
    cowplot::theme_cowplot() +
    theme(legend.position = "top",legend.direction = "horizontal",legend.title = element_blank()) +
    scale_alpha_continuous(range = c(1,0.5),guide = "none")
ggsave("CombinedCovariates.png",device = "png",
       dpi = 300,width = 8,height = 5,bg="white")
# Separate
# Center = attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]
# Scale = 529.73
mod2 %>%
    spread_draws(b0,b2, b[cov],f0,f2, f[cov]) %>%
    filter(cov == 1) %>%
    expand_grid(elev = seq(min(c(Xcovs$Elev_m_EPQS,Xcovs2$Elev_m_EPQS)),
                           max(c(Xcovs$Elev_m_EPQS,Xcovs2$Elev_m_EPQS)),0.2)) %>%
    mutate(psi1 = plogis(b0 + b * elev),
           psi2 = plogis(f0 + f * elev)
    ) %>% pivot_longer(cols = c(psi1,psi2),
                       names_to = "Species",
                       values_to = "psi") %>%
    ggplot(aes(x = elev * attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]] + attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]], y = psi)) +
    stat_lineribbon(aes(fill = Species,alpha = after_stat(.width)),.width = c(0.50,0.95),point_interval = "median_qi") +
    geom_rug(data = data.frame(elev = c(Xcovs$Elev_m_EPQS,Xcovs2$Elev_m_EPQS),psi = 0),alpha = 0.5) +
    facet_grid(~factor(Species,labels = c("Northern Leopard Frog","American Bullfrog"))) +
    xlab("Elevation (m)") +
    ylab("Occupancy Probability") +
    scale_fill_manual(values = c("#019e72","#d65e00")) +
    cowplot::theme_cowplot() +
    theme(legend.position = "none") +
    scale_alpha_continuous(range = c(1,0.5))
ggsave("Elev.png",
       device = "png",dpi = 300,width = 8,height = 5,bg="white")


mod2 %>%
    spread_draws(b0,b2, b[cov],f0,f2, f[cov]) %>%
    filter(cov == 2) %>%
    expand_grid(spi = seq(min(c(Xcovs$SPI_Diff_Scaled,Xcovs2$SPI_Diff_Scaled)),
                          max(c(Xcovs$SPI_Diff_Scaled,Xcovs2$SPI_Diff_Scaled)),0.1)) %>%
    mutate(psi1 = plogis(b0 + b * spi),
           psi2 = plogis(f0 + f * spi)
    ) %>% pivot_longer(cols = c(psi1,psi2),
                       names_to = "Species",
                       values_to = "psi") %>%
    ggplot(aes(x = spi, y = psi)) +
    stat_lineribbon(aes(fill = Species,alpha = after_stat(.width)),.width = c(0.50,0.95),
                    point_interval = "median_qi") +
    geom_rug(data = data.frame(spi = c(Xcovs$SPI_Diff_Scaled,Xcovs2$SPI_Diff_Scaled),psi = 0),
             alpha = 0.5) +
    facet_grid(~factor(Species,labels = c("Northern Leopard Frog","American Bullfrog"))) +
    xlab("Change in SPI") +
  ylab("Occupancy Probability") +
  scale_fill_manual(values = c("#019e72","#d65e00")) +
  cowplot::theme_cowplot() +
  theme(legend.position = "none") +
  scale_alpha_continuous(range = c(1,0.5))
ggsave("SPI.png",device = "png",
       dpi = 300,width = 8,height = 5,bg="white")

# Scale= 0.146
# Center= 0.064
mod2 %>%
    spread_draws(b0,b2,b[cov],f0,f2,f[cov]) %>%
    filter(cov == 3) %>%
    expand_grid(spi = seq(min(c(Xcovs$LandUse2023_Developed,Xcovs2$LandUse2023_Developed)),
                          max(c(Xcovs$LandUse2023_Developed,Xcovs2$LandUse2023_Developed)),0.2)) %>%
    mutate(psi = plogis(b0 + b * spi),
           psi2 = plogis(f0 + f * spi)
    ) %>% pivot_longer(cols = c(psi,psi2),
                       names_to = "Species",
                       values_to = "psi") %>%
  ggplot(aes(x = spi*attributes(scale(c(NLF$LandUse2023_Developed,NLF2$LandUse2023_Developed)))[[3]] + attributes(scale(c(NLF$LandUse2023_Developed,NLF2$LandUse2023_Developed)))[[2]], y = psi)) +
      stat_lineribbon(aes(fill = Species,alpha = after_stat(.width)),.width = c(0.50,0.95),point_interval = "median_qi") +
  geom_rug(data = data.frame(spi = c(Xcovs$LandUse2023_Developed,Xcovs2$LandUse2023_Developed),psi=0),
           alpha=0.5) +
  facet_grid(~factor(Species,labels = c("Northern Leopard Frog","American Bullfrog"))) +
  xlab("Developed Land 2023") +
  ylab("Occupancy Probability") +
  scale_fill_manual(values = c("#019e72","#d65e00")) +
  cowplot::theme_cowplot() +
  theme(legend.position = "none") +
  scale_alpha_continuous(range = c(1,0.5))
ggsave("Dev.png",device = "png",
       dpi = 300,width = 8,height = 5,bg="white")
# Ecoregions
mod2 %>%
    spread_draws(b0,b1[reg],f0,f1[reg]) %>%
    mutate(psi1 = plogis(b0 + b1),
           psi2 = plogis(f0 + f1)
    ) %>% pivot_longer(cols = c(psi1,psi2),
                       names_to = "Species",
                       values_to = "psi") %>%
  mutate(reg = ecoregions[reg],Species = factor(Species,labels = c("Northern Leopard Frog","American Bullfrog"))) %>%
  ggplot(aes(x = "",fill = Species, y = psi)) +
  stat_halfeye(.width = c(0.50,0.95),point_interval = "median_qi",
               position = position_dodge(width = 0.5)) +
  facet_grid(~reg,labeller = label_wrap_gen(width = 16)) +
  xlab("Ecoregion") + ylab("Occupancy Probability") +
  scale_fill_manual(values = c("#019e72","#d65e00")) +
  cowplot::theme_cowplot() +
  theme(legend.position = c(0.2, 0.9),legend.title = element_blank()) +
  scale_alpha_continuous(range = c(1,0.5))
ggsave("Eco.png",device = "png",
       dpi = 300,width = 8,height = 5,bg="white")

# Bullfrogs
mod2 %>%
    spread_draws(b0,b4[int]) %>%
    pivot_wider(names_from = int,values_from = b4,names_prefix = "b4_") %>%
    mutate(Ainv = plogis(b0),
           bf = plogis(b0 + b4_1 + b4_2),
           nbf = plogis(b0 + b4_1)) %>%
    pivot_longer(cols = c(Ainv,bf,nbf),names_to = "bf",values_to = "psi") %>%
  mutate(bf = factor(bf,labels = c("Non-Invaded | Bullfrog = 0","Invaded | Bullfrog = 1","Invaded | Bullfrog = 0"))) %>%
    ggplot(aes(y = psi,x = bf,fill = bf,shape = bf)) +
    stat_halfeye(.width = c(0.50,0.95),point_interval = "median_qi") +
    ylab("Occupancy Probability") + xlab("") +
    scale_fill_manual(values = c("#019e72","#d65e00","#e59f00")) +
    cowplot::theme_cowplot() +
    theme(legend.position = "none")
ggsave("BFxNLF.png",device = "png",
       dpi = 600,width = 8,height = 5,bg="white")
# From mod1 YSLO
mod1 %>%
    spread_draws(b0,b2,b3,f0,f2,f3) %>%
    expand_grid(years = seq(min(Xcovs$yslobs,na.rm = T),
                            max(Xcovs$yslobs,na.rm = T),0.2)) %>%
    mutate(psi1 = plogis(b0 + b2 + b3 * years),
           psi2 = plogis(f0 + f2 + f3 * years)) %>%
    pivot_longer(cols = c(psi1,psi2),
                 names_to = "Species",
                 values_to = "psi") %>%
    ggplot(aes(x = years * attributes(scale(NLF$yslobs))[[3]] + attributes(scale(NLF$yslobs))[[2]], y = psi)) +
    stat_lineribbon(aes(fill = Species,alpha = after_stat(.width)),.width = c(0.50,0.95),point_interval = "median_qi") +
    facet_grid(~factor(Species,labels = c("Northern Leopard Frog","American Bullfrog"))) +
    geom_rug(data = data.frame(years = Xcovs$yslobs[,1], psi = 0)) +
    ylab("Occupancy Probability") +
    xlab("Years Since Last Leopard Frog Observation") +
    scale_fill_manual(values = c("#019e72","#d65e00")) +
    cowplot::theme_cowplot() +
    theme(legend.position = "none") +
    scale_alpha_continuous(range = c(1,0.5))
ggsave("YearsSince.png",device = "png",dpi = 600,width = 8,height = 5,bg = "white")

# From detection models
## scale: 47.64756
## center: 207.6276
mod2 %>%
  spread_draws(a0[dat],a2[sq,dat],g0[dat],g2[sq,dat]) %>% filter(dat < 3) %>%
  pivot_wider(names_from = sq,values_from = c(a2,g2)) %>%
  expand_grid(jday = seq(-3,#min(c(jdata2$jday,jdata2$jday2),na.rm=T),
                         max(c(jdata2$jday,jdata2$jday2),na.rm=T),0.2)) %>%
  mutate(p = plogis(a0 + a2_1 * jday + a2_2 * jday*jday),
         p2 = plogis(g0 + g2_1 * jday + g2_2 * jday*jday),
         dat = factor(dat,labels = c("eDNA","Traditional Methods"))
  ) %>% pivot_longer(cols = c(p,p2),
                     names_to = "Species",
                     values_to = "p") %>%
  ggplot(aes(x = jday*attributes(scale(c(NLF$jday,NLF2$jday)))[[3]] + attributes(scale(c(NLF$jday,NLF2$jday)))[[2]], y = p)) +
  stat_lineribbon(aes(fill = Species,alpha = after_stat(.width)),
                  .width = c(0.50,0.95),point_interval = "median_qi") +
  # Rows = survey method, columns = species, as in published Figure S2.3.
  facet_grid(factor(dat,labels = c("eDNA","VES")) ~ factor(Species,labels = c("Northern Leopard Frog","American Bullfrog"))) +
  geom_rug(data = data.frame(jday = c(jdata2$jday,jdata2$jday2),p = 0)) +
  xlab("Day of Year") +
  ylab("Detection Probability") +
  scale_fill_manual(values = c("#019e72","#d65e00")) +
  cowplot::theme_cowplot() +
  theme(legend.position = "none") +
  scale_alpha_continuous(range = c(1,0.5))
ggsave("Jday.png",device = "png",
       dpi = 300,width = 8,height = 5,bg="white")

mod1 %>%
  spread_draws(a0[dat],a1[dat],g0[dat],g1[dat]) %>% filter(dat < 3) %>%
  filter(dat == 2) %>%
  expand_grid(perim = seq(min(perim,na.rm=T),
                          max(perim,na.rm=T),0.2)) %>%
  mutate(p = plogis(a0 + a1 * perim),
         p2 = plogis(g0 + g1 * perim),
         dat = factor(dat,labels = c("Traditional Methods"))
  ) %>% pivot_longer(cols = c(p,p2),
                     names_to = "Species",
                     values_to = "p") %>%
  ggplot(aes(x = perim*mean(NLF$Perimeter_m,na.rm=T) + sd(NLF$Perimeter_m,na.rm=T), y = p)) +
  stat_lineribbon(aes(fill = Species,alpha = after_stat(.width)),
                  .width = c(0.50,0.95),point_interval = "median_qi") +
  facet_grid(dat~factor(Species,labels = c("Northern Leopard Frog","American Bullfrog"))) +
  geom_rug(data = data.frame(perim = c(jdata2$perim,jdata2$perim),p = 0)) +
  xlab("Perimeter Searched (m)") +
  ylab("Detection Probability") +
  scale_fill_manual(values = c("#019e72","#d65e00")) +
  cowplot::theme_cowplot() +
  theme(legend.position = "none") +
  scale_alpha_continuous(range = c(1,0.5))
ggsave("Perimeter.png",device = "png",dpi = 300,width = 8,height = 5,bg = "white")


mod1 %>%
    spread_draws(a0[dat],a1[dat],g0[dat],g1[dat]) %>% filter(dat < 3) %>%
    filter(dat == 1) %>%
    expand_grid(vol = seq(min(inhib,na.rm=T),
                          max(inhib,na.rm=T),0.2)) %>%
    mutate(p = plogis(a0 + a1 * vol),
           p2 = plogis(g0 + g1 * vol),
           dat = factor(dat,labels = c("eDNA"))
    ) %>% pivot_longer(cols = c(p,p2),
                       names_to = "Species",
                       values_to = "p") %>%
    ggplot(aes(x = vol, y = p)) +
    stat_lineribbon(aes(fill = Species,alpha = after_stat(.width)),
                  .width = c(0.50,0.95),point_interval = "median_qi") +
    facet_grid(dat~factor(Species,labels = c("Northern Leopard Frog","American Bullfrog"))) +
    xlab("eDNA Inhibition Score") +
    ylab("Detection Probability") +
    scale_fill_manual(values = c("#019e72","#d65e00")) +
    cowplot::theme_cowplot() +
    theme(legend.position = "none") +
    scale_alpha_continuous(range = c(1,0.5))
ggsave("Inhib.png",device = "png",dpi = 300,
       width = 8,height = 5,bg = "white")


# -----------------------------------------------------------------------------
# 6. Derived quantities and summary tables
#
#    6a. Detection probabilities by method and species (mod2).
#    6b. Occupancy effect sizes as odds ratios and probabilities: historical
#        status and years-since-last-observation (mod1); elevation, SPI,
#        development, ecoregion and the bullfrog interaction (mod2).
#    6c. Detection effect sizes: day-of-year peak, perimeter, inhibition, and
#        the data-source random effect (mod2).
#
#    Results print to the console; none are written to file.
# -----------------------------------------------------------------------------

# 6a. Detection ####
# NLF Base
mod2 %>%
    spread_draws(a0[dat],g0[dat]) %>%
    filter(dat > 1) %>%
    mutate(p = plogis(a0),
           p0 = plogis(a0),
           #p = plogis(g0),
           #p0 = plogis(g0),
           dat = c("n","Historical","Rangewide")[dat]
    ) %>%
  pivot_longer(cols = c("p0","p"),values_to = "p") %>%
  group_by(dat) %>%
  summarise(mean = mean(p),
            LCI = HDInterval::hdi(p,credMass = 0.95)[1],
            UCI = HDInterval::hdi(p,credMass = 0.95)[2])

mod2 %>%
    spread_draws(a0[dat],g0[dat]) %>%
    filter(dat == 1) %>%
    mutate(p = plogis(a0),
           p0 = plogis(a0),
           #p = plogis(g0),
           #p0 = plogis(g0),
           dat = c("n","Historical","Rangewide")[dat]
    ) %>%
    pivot_longer(cols = c("p0","p"),values_to = "p") %>%
    group_by(dat) %>%
    summarise(mean = mean(p),
              LCI = HDInterval::hdi(p,credMass = 0.95)[1],
              UCI = HDInterval::hdi(p,credMass = 0.95)[2])
# NLF Lentic
mod2 %>%
    spread_draws(a0[dat],a4,g0[dat],g4) %>%
    filter(dat == 1) %>%
    mutate(p = plogis(a0 + a4),
           p0 = plogis(a0),
           #p = plogis(g0 + g4),
           #p0 = plogis(g0),
           dat = factor(dat,labels = c("eDNA"))
    ) %>%
  pivot_longer(cols = c("p0","p"),values_to = "p") %>%
  group_by(name) %>%
  summarise(mean = mean(p),
            LCI = HDInterval::hdi(p,credMass = 0.95)[1],
            UCI = HDInterval::hdi(p,credMass = 0.95)[2])
# NLF eDNA volume
mod2 %>%
    spread_draws(a0[dat],a1[dat],g0[dat],g1[dat]) %>%
    filter(dat == 1) %>%
    expand_grid(val = c((c(500,1000) - sd(unlist(NLF[,12:15]),na.rm=T)) / mean(unlist(NLF[,12:15]),na.rm=T))) %>%   # original code: NLF[,13:16]
    mutate(p = plogis(a0 + a1 * val),
           #p0 = plogis(a0),
           #p = plogis(g0 + g1 * val),
           #p0 = plogis(g0),
           dat = factor(dat,labels = c("eDNA")),val = factor(val,labels = c("low","high"))
    ) %>%
  pivot_wider(names_from = "val",values_from = p) %>%
  summarise(mean = mean(high - low),
            LCI = HDInterval::hdi(high - low,credMass = 0.95)[1],
            UCI = HDInterval::hdi(high - low,credMass = 0.95)[2])
# BF Base
mod2 %>%
    spread_draws(a0[dat],g0[dat]) %>%
    filter(dat > 1) %>%
    mutate(#p = plogis(a0),
           #p0 = plogis(a0),
           p = plogis(g0),
           p0 = plogis(g0),
           dat = c("n","Historical","Rangewide")[dat]
    ) %>%
  pivot_longer(cols = c("p0","p"),values_to = "p") %>%
  group_by(dat) %>%
  summarise(mean = mean(p),
            LCI = HDInterval::hdi(p,credMass = 0.95)[1],
            UCI = HDInterval::hdi(p,credMass = 0.95)[2])
mod2 %>%
    spread_draws(a0[dat],g0[dat]) %>%
    filter(dat == 1) %>%
    mutate(#p = plogis(a0),
           #p0 = plogis(a0),
           p = plogis(g0),
           p0 = plogis(g0),
           dat = c("n","Historical","Rangewide")[dat]
    ) %>%
    pivot_longer(cols = c("p0","p"),values_to = "p") %>%
    group_by(dat) %>%
    summarise(mean = mean(p),
              LCI = HDInterval::hdi(p,credMass = 0.95)[1],
              UCI = HDInterval::hdi(p,credMass = 0.95)[2])
# Bullfrog lentic
mod2 %>%
    spread_draws(a0[dat],a4,g0[dat],g4) %>% filter(dat < 3) %>%
    filter(dat == 1) %>%
    mutate(#p = plogis(a0 + a4),
           #p0 = plogis(a0),
           p = plogis(g0 + g4),
           p0 = plogis(g0),
           dat = factor(dat,labels = c("eDNA"))
    ) %>%
  pivot_longer(cols = c("p0","p"),values_to = "p") %>%
  group_by(name) %>%
  summarise(mean = mean(p),
            LCI = HDInterval::hdi(p,credMass = 0.95)[1],
            UCI = HDInterval::hdi(p,credMass = 0.95)[2])


# 6b. Occupancy effect sizes ####
# Effect of Historical
cbind(
exp(MCMCsummary(mod1,"b2",round=2,probs = c(0.025,0.25,0.75,0.975))[1]),
exp(MCMCsummary(mod1,"b2",round=2,probs = c(0.025,0.25,0.75,0.975))[3]),
exp(MCMCsummary(mod1,"b2",round=2,probs = c(0.025,0.25,0.75,0.975))[4]),
exp(MCMCsummary(mod1,"b2",round=2,probs = c(0.025,0.25,0.75,0.975))[5]),
exp(MCMCsummary(mod1,"b2",round=2,probs = c(0.025,0.25,0.75,0.975))[6])
)

cbind(
exp(MCMCsummary(mod1,"f2",round=2,probs = c(0.025,0.25,0.75,0.975))[1]),
exp(MCMCsummary(mod1,"f2",round=2,probs = c(0.025,0.25,0.75,0.975))[3]),
exp(MCMCsummary(mod1,"f2",round=2,probs = c(0.025,0.25,0.75,0.975))[4]),
exp(MCMCsummary(mod1,"f2",round=2,probs = c(0.025,0.25,0.75,0.975))[5]),
exp(MCMCsummary(mod1,"f2",round=2,probs = c(0.025,0.25,0.75,0.975))[6])
)

# Effect of 25-year increase in YSLO
# pull the full posterior draws for b3 (not the rounded summary)
b3 <- mod1$sims.list$b3    # works for mcmc.list / matrix-coercible objects

mu <- 35.04   # mean used to standardize A
sdv <- 28.31  # SD used to standardize A

# odds ratio comparing A = 35 vs A = 10, computed per draw
or_draws <- exp(b3 * (35 - 30) / sdv)   # mean cancels; only the gap matters

quantile(or_draws, c(0.025, 0.25, 0.5, 0.75, 0.975))
mean(or_draws)

# Effect of 5-year increase in YSLO
cbind(
exp(MCMCsummary(mod1,"f3",round=2,probs = c(0.025,0.25,0.75,0.975))[1] * (15 - 35.04) / 28.31) / exp(MCMCsummary(mod1,"f3",round=2,probs = c(0.025,0.25,0.75,0.975))[1] * (10 - 35.04) / 28.31),
exp(MCMCsummary(mod1,"f3",round=2,probs = c(0.025,0.25,0.75,0.975))[3] * (15 - 35.04) / 28.31) / exp(MCMCsummary(mod1,"f3",round=2,probs = c(0.025,0.25,0.75,0.975))[3] * (10 - 35.04) / 28.31),
exp(MCMCsummary(mod1,"f3",round=2,probs = c(0.025,0.25,0.75,0.975))[4] * (15 - 35.04) / 28.31) / exp(MCMCsummary(mod1,"f3",round=2,probs = c(0.025,0.25,0.75,0.975))[4] * (10 - 35.04) / 28.31),
exp(MCMCsummary(mod1,"f3",round=2,probs = c(0.025,0.25,0.75,0.975))[5] * (15 - 35.04) / 28.31) / exp(MCMCsummary(mod1,"f3",round=2,probs = c(0.025,0.25,0.75,0.975))[5] * (10 - 35.04) / 28.31),
exp(MCMCsummary(mod1,"f3",round=2,probs = c(0.025,0.25,0.75,0.975))[6] * (15 - 35.04) / 28.31) / exp(MCMCsummary(mod1,"f3",round=2,probs = c(0.025,0.25,0.75,0.975))[6] * (10 - 35.04) / 28.31)
)
## as probs
mod1 %>%
    spread_draws(b0,b2,b3,f0,f2,f3) %>%
    expand_grid(years = c((10 - attributes(scale(NLF$yslobs))[[2]]) / attributes(scale(NLF$yslobs))[[3]],(100 - attributes(scale(NLF$yslobs))[[2]]) / attributes(scale(NLF$yslobs))[[3]])) %>%
    mutate(psi1 = plogis(b0 + b2 + b3 * years),
           psi2 = plogis(f0 + f2 + f3 * years)) %>%
    pivot_longer(cols = c(psi1,psi2),
                 names_to = "Species",
                 values_to = "psi") %>%
  group_by(Species,years) %>% summarise(mean = mean(psi), qi(psi))
# Effect of BF
cbind(
exp(MCMCsummary(mod1,"b4",round=2,probs = c(0.025,0.25,0.75,0.975))[1]),
exp(MCMCsummary(mod1,"b4",round=2,probs = c(0.025,0.25,0.75,0.975))[3]),
exp(MCMCsummary(mod1,"b4",round=2,probs = c(0.025,0.25,0.75,0.975))[4]),
exp(MCMCsummary(mod1,"b4",round=2,probs = c(0.025,0.25,0.75,0.975))[5]),
exp(MCMCsummary(mod1,"b4",round=2,probs = c(0.025,0.25,0.75,0.975))[6])
)

# Model with covariates
## elevation
cbind(
exp(MCMCsummary(mod2,"b[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[1] * (1500 - attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]]) / exp(MCMCsummary(mod2,"b[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[1] * (1000 - attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]]),
exp(MCMCsummary(mod2,"b[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[3] * (1500 - attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]]) / exp(MCMCsummary(mod2,"b[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[3] * (1000 - attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]]),
exp(MCMCsummary(mod2,"b[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[4] * (1500 - attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]]) / exp(MCMCsummary(mod2,"b[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[4] * (1000 - attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]]),
exp(MCMCsummary(mod2,"b[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[5] * (1500 - attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]]) / exp(MCMCsummary(mod2,"b[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[5] * (1000 - attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]]),
exp(MCMCsummary(mod2,"b[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[6] * (1500 - attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]]) / exp(MCMCsummary(mod2,"b[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[6] * (1000 - attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]])
)
mod2 %>%
    spread_draws(b0,b2, b[cov],f0,f2, f[cov]) %>%
    filter(cov == 1) %>%
    expand_grid(elev = c((2000 - attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]],
                         (1000 - attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]])
                ) %>%
    mutate(psi1 = plogis(b0 + b * elev),
           psi2 = plogis(f0 + f * elev)
    ) %>% pivot_longer(cols = c(psi1,psi2),
                       names_to = "Species",
                       values_to = "psi") %>%
  group_by(Species,elev) %>% summarise(mean = mean(psi), qi(psi))
## SPI
cbind(
exp(MCMCsummary(mod2,"b[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[1] * (1)),
exp(MCMCsummary(mod2,"b[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[3] * (1)),
exp(MCMCsummary(mod2,"b[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[4] * (1)),
exp(MCMCsummary(mod2,"b[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[5] * (1)),
exp(MCMCsummary(mod2,"b[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[6] * (1))
)
mod2 %>%
    spread_draws(b0,b2, b[cov],f0,f2, f[cov]) %>%
    filter(cov == 2) %>%
    expand_grid(spi = quantile(c(Xcovs$SPI_Diff_Scaled,Xcovs2$SPI_Diff_Scaled))[c(2,4)]
                ) %>%
    mutate(psi1 = plogis(b0 + b * spi),
           psi2 = plogis(f0 + f * spi)
    ) %>% pivot_longer(cols = c(psi1,psi2),
                       names_to = "Species",
                       values_to = "psi") %>%
    group_by(Species,spi) %>% summarise(mean = mean(psi), qi(psi))
## Development
# Scale= 0.147
# Center= 0.065
cbind(
exp(MCMCsummary(mod2,"b[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[1] * (0.5 - 0.065) / 0.147) / exp(MCMCsummary(mod2,"b[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[1] * (0.4 - 0.065) / 0.147),
exp(MCMCsummary(mod2,"b[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[3] * (0.5 - 0.065) / 0.147) / exp(MCMCsummary(mod2,"b[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[3] * (0.4 - 0.065) / 0.147),
exp(MCMCsummary(mod2,"b[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[4] * (0.5 - 0.065) / 0.147) / exp(MCMCsummary(mod2,"b[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[4] * (0.4 - 0.065) / 0.147),
exp(MCMCsummary(mod2,"b[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[5] * (0.5 - 0.065) / 0.147) / exp(MCMCsummary(mod2,"b[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[5] * (0.4 - 0.065) / 0.147),
exp(MCMCsummary(mod2,"b[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[6] * (0.5 - 0.065) / 0.147) / exp(MCMCsummary(mod2,"b[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[6] * (0.4 - 0.065) / 0.147)
)
mod2 %>%
    spread_draws(b0,b2, b[cov],f0,f2, f[cov]) %>%
    filter(cov == 3) %>%
    expand_grid(dev = c((0.75 - attributes(scale(c(NLF$LandUse2023_Developed,NLF2$LandUse2023_Developed)))[[2]]) / attributes(scale(c(NLF$LandUse2023_Developed,NLF2$LandUse2023_Developed)))[[3]],
                         (0.25 - attributes(scale(c(NLF$LandUse2023_Developed,NLF2$LandUse2023_Developed)))[[2]]) / attributes(scale(c(NLF$LandUse2023_Developed,NLF2$LandUse2023_Developed)))[[3]])
                ) %>%
    mutate(psi1 = plogis(b0 + b * dev),
           psi2 = plogis(f0 + f * dev)
    ) %>% pivot_longer(cols = c(psi1,psi2),
                       names_to = "Species",
                       values_to = "psi") %>%
    group_by(Species,dev) %>% summarise(mean = mean(psi), qi(psi))
## Region
cbind(ecoregions,
      exp(MCMCsummary(mod2,"b1",round=2,probs = c(0.025,0.25,0.75,0.975))[1]),
      exp(MCMCsummary(mod2,"b1",round=2,probs = c(0.025,0.25,0.75,0.975))[3]),
      exp(MCMCsummary(mod2,"b1",round=2,probs = c(0.025,0.25,0.75,0.975))[4]),
      exp(MCMCsummary(mod2,"b1",round=2,probs = c(0.025,0.25,0.75,0.975))[5]),
      exp(MCMCsummary(mod2,"b1",round=2,probs = c(0.025,0.25,0.75,0.975))[6])
      )
## BF
cbind(exp(MCMCsummary(mod2,"b4",round=2,probs = c(0.025,0.25,0.75,0.975))[1]),
      exp(MCMCsummary(mod2,"b4",round=2,probs = c(0.025,0.25,0.75,0.975))[3]),
      exp(MCMCsummary(mod2,"b4",round=2,probs = c(0.025,0.25,0.75,0.975))[4]),
      exp(MCMCsummary(mod2,"b4",round=2,probs = c(0.025,0.25,0.75,0.975))[5]),
      exp(MCMCsummary(mod2,"b4",round=2,probs = c(0.025,0.25,0.75,0.975))[6])
      )

# Occupancy at the reference ecoregion (Cold Deserts), as in Figure 3
mod2 %>%
  spread_draws(b0,b4[int]) %>%
  pivot_wider(names_from = int,values_from = b4,names_prefix = "b4_") %>%
  mutate(Ainv = plogis(b0),
         bf = plogis(b0 + b4_1 + b4_2),
         nbf = plogis(b0 + b4_1)) %>%
  pivot_longer(cols = c(Ainv,bf,nbf),
                       names_to = "Species",
                       values_to = "psi") %>%
  group_by(Species) %>% summarise(mean = mean(psi), qi(psi))


# 6c. Detection effect sizes ####
## jday
# Effect of Jday
mod2 %>%
  spread_draws(a2[sq,mod],g2[sq,mod]) %>%
  pivot_wider(names_from = c(sq),values_from = c(a2,g2)) %>%
  mutate(Cr = -(a2_1/(2*a2_2)),Cr2 = -(g2_1/(2*g2_2))) %>%
  pivot_longer(cols = c(Cr,Cr2),values_to = "Cr") %>%
  group_by(mod,name) %>%
  summarise(mean = mean(Cr)*attributes(scale(c(NLF$jday,NLF2$jday)))[[3]] + attributes(scale(c(NLF$jday,NLF2$jday)))[[2]],
            LCI = HDInterval::hdi(Cr)[1]*attributes(scale(c(NLF$jday,NLF2$jday)))[[3]] + attributes(scale(c(NLF$jday,NLF2$jday)))[[2]],
            UCI = HDInterval::hdi(Cr)[2]*attributes(scale(c(NLF$jday,NLF2$jday)))[[3]] + attributes(scale(c(NLF$jday,NLF2$jday)))[[2]]) %>%
  mutate(mean = format(as.Date(mean), "%B %d"),
         LCI = format(as.Date(LCI), "%B %d"),
         UCI = format(as.Date(UCI), "%B %d"))
## perim
cbind(
  exp(MCMCsummary(mod2,"a1[2]",round=2,ISB=F,exact=T,c(0.025,0.25,0.75,0.975))[1] * (300 - mean(NLF$Perimeter_m,na.rm=T)) / sd(NLF$Perimeter_m,na.rm=T)) / exp(MCMCsummary(mod2,"a1[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[1] * (250 - mean(NLF$Perimeter_m,na.rm=T)) / sd(NLF$Perimeter_m,na.rm=T)),
exp(MCMCsummary(mod2,"a1[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[3] * (300 - mean(NLF$Perimeter_m,na.rm=T)) / sd(NLF$Perimeter_m,na.rm=T)) / exp(MCMCsummary(mod2,"a1[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[3] * (250 - mean(NLF$Perimeter_m,na.rm=T)) / sd(NLF$Perimeter_m,na.rm=T)),
exp(MCMCsummary(mod2,"a1[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[4] * (300 - mean(NLF$Perimeter_m,na.rm=T)) / sd(NLF$Perimeter_m,na.rm=T)) / exp(MCMCsummary(mod2,"a1[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[4] * (250 - mean(NLF$Perimeter_m,na.rm=T)) / sd(NLF$Perimeter_m,na.rm=T)),
exp(MCMCsummary(mod2,"a1[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[5] * (300 - mean(NLF$Perimeter_m,na.rm=T)) / sd(NLF$Perimeter_m,na.rm=T)) / exp(MCMCsummary(mod2,"a1[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[5] * (250 - mean(NLF$Perimeter_m,na.rm=T)) / sd(NLF$Perimeter_m,na.rm=T)),
exp(MCMCsummary(mod2,"a1[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[6] * (300 - mean(NLF$Perimeter_m,na.rm=T)) / sd(NLF$Perimeter_m,na.rm=T)) / exp(MCMCsummary(mod2,"a1[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[6] * (250 - mean(NLF$Perimeter_m,na.rm=T)) / sd(NLF$Perimeter_m,na.rm=T))
)
mod2 %>%
  spread_draws(a0[dat],a1[dat],g0[dat],g1[dat]) %>% filter(dat < 3) %>%
  filter(dat == 2) %>%
  expand_grid(perim = c((100 - mean(NLF$Perimeter_m,na.rm=T)) / sd(NLF$Perimeter_m,na.rm=T),
                        (1000 - mean(NLF$Perimeter_m,na.rm=T)) / sd(NLF$Perimeter_m,na.rm=T))) %>%
  mutate(p = plogis(a0 + a1 * perim),
         p2 = plogis(g0 + g1 * perim),
         dat = factor(dat,labels = c("VES"))
  ) %>% pivot_longer(cols = c(p,p2),
                     names_to = "Species",
                     values_to = "p") %>%
  group_by(Species,perim) %>% summarise(mean = mean(p), qi(p))


# BF
## inhib
mod2 %>%
    spread_draws(a0[dat],a1[dat],g0[dat],g1[dat]) %>% filter(dat < 3) %>%
    filter(dat == 1) %>%
    expand_grid(vol = c(0,1)) %>%
    mutate(p = plogis(a0 + a1 * vol),
           p2 = plogis(g0 + g1 * vol),
           dat = factor(dat,labels = c("eDNA"))
    ) %>% pivot_longer(cols = c(p,p2),
                       names_to = "Species",
                       values_to = "p") %>%
  group_by(Species,vol) %>% summarise(mean = mean(p), qi(p))

## perim
cbind(
  exp(MCMCsummary(mod2,"g1[2]",round=2,ISB=F,exact=T,hpd_prob = 0.9,HPD = T)[1] * (300 - mean(NLF$Perimeter_m,na.rm=T)) / sd(NLF$Perimeter_m,na.rm=T)) / exp(MCMCsummary(mod2,"g1[2]",round=2,ISB=F,exact=T,hpd_prob = 0.9,HPD = T)[1] * (250 - mean(NLF$Perimeter_m,na.rm=T)) / sd(NLF$Perimeter_m,na.rm=T)),
exp(MCMCsummary(mod2,"g1[2]",round=2,ISB=F,exact=T,hpd_prob = 0.9,HPD = T)[3] * (300 - mean(NLF$Perimeter_m,na.rm=T)) / sd(NLF$Perimeter_m,na.rm=T)) / exp(MCMCsummary(mod2,"g1[2]",round=2,ISB=F,exact=T,hpd_prob = 0.9,HPD = T)[3] * (250 - mean(NLF$Perimeter_m,na.rm=T)) / sd(NLF$Perimeter_m,na.rm=T)),
exp(MCMCsummary(mod2,"g1[2]",round=2,ISB=F,exact=T,hpd_prob = 0.9,HPD = T)[4] * (300 - mean(NLF$Perimeter_m,na.rm=T)) / sd(NLF$Perimeter_m,na.rm=T)) / exp(MCMCsummary(mod2,"g1[2]",round=2,ISB=F,exact=T,hpd_prob = 0.9,HPD = T)[4] * (250 - mean(NLF$Perimeter_m,na.rm=T)) / sd(NLF$Perimeter_m,na.rm=T))
)
## elevation
1 / cbind(
exp(MCMCsummary(mod2,"f[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[1] * (1500 - 1823.77) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]]) / exp(MCMCsummary(mod2,"f[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[1] * (1000 - 1823.77) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]]),
exp(MCMCsummary(mod2,"f[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[3] * (1500 - 1823.77) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]]) / exp(MCMCsummary(mod2,"f[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[3] * (1000 - attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) / 529.73),
exp(MCMCsummary(mod2,"f[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[4] * (1500 - 1823.77) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]]) / exp(MCMCsummary(mod2,"f[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[4] * (1000 - attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) / 529.73),
exp(MCMCsummary(mod2,"f[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[5] * (1500 - 1823.77) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]]) / exp(MCMCsummary(mod2,"f[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[5] * (1000 - attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) / 529.73),
exp(MCMCsummary(mod2,"f[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[6] * (1500 - 1823.77) / attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[3]]) / exp(MCMCsummary(mod2,"f[1]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[6] * (1000 - attributes(scale(c(NLF$Elev_m_EPQS,NLF2$Elev_m_EPQS)))[[2]]) / 529.73)
)
## SPI
cbind(
exp(MCMCsummary(mod2,"f[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[1] * (1)),
exp(MCMCsummary(mod2,"f[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[3] * (1)),
exp(MCMCsummary(mod2,"f[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[4] * (1)),
exp(MCMCsummary(mod2,"f[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[5] * (1)),
exp(MCMCsummary(mod2,"f[2]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[6] * (1))
)
## Development
# Scale= 0.146
# Center= 0.064
cbind(
exp(MCMCsummary(mod2,"f[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[1] * (0.5 - 0.064) / 0.146) / exp(MCMCsummary(mod2,"f[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[1] * (0.4 - 0.064) / 0.146),
exp(MCMCsummary(mod2,"f[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[3] * (0.5 - 0.064) / 0.146) / exp(MCMCsummary(mod2,"f[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[3] * (0.4 - 0.064) / 0.146),
exp(MCMCsummary(mod2,"f[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[4] * (0.5 - 0.064) / 0.146) / exp(MCMCsummary(mod2,"f[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[4] * (0.4 - 0.064) / 0.146),
exp(MCMCsummary(mod2,"f[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[5] * (0.5 - 0.064) / 0.146) / exp(MCMCsummary(mod2,"f[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[5] * (0.4 - 0.064) / 0.146),
exp(MCMCsummary(mod2,"f[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[6] * (0.5 - 0.064) / 0.146) / exp(MCMCsummary(mod2,"f[3]",round=2,ISB=F,exact=T,probs = c(0.025,0.25,0.75,0.975))[6] * (0.4 - 0.064) / 0.146)
)
## Region
cbind(ecoregions,
      exp(MCMCsummary(mod2,"f1",round=2,probs = c(0.025,0.25,0.75,0.975))[1]),
      exp(MCMCsummary(mod2,"f1",round=2,probs = c(0.025,0.25,0.75,0.975))[3]),
      exp(MCMCsummary(mod2,"f1",round=2,probs = c(0.025,0.25,0.75,0.975))[4]),
      exp(MCMCsummary(mod2,"f1",round=2,probs = c(0.025,0.25,0.75,0.975))[5]),
      exp(MCMCsummary(mod2,"f1",round=2,probs = c(0.025,0.25,0.75,0.975))[6])
      )

# NLF v. BF comps
mod2 %>% spread_draws(b[cov],f[cov]) %>% filter(cov == 2) %>% mutate(comp = exp(f) / exp(b)) %>% summarise(mean=mean(comp), hdi(comp,.width = 0.9))
## Reg
mod2 %>% spread_draws(b1[reg],f1[reg]) %>% group_by(reg) %>% mutate(comp = exp(f1) / exp(b1)) %>% summarise(mean=mean(comp),LCI = HDInterval::hdi(comp,credMass = 0.95)[1],UCI = HDInterval::hdi(comp,credMass = 0.9)[2])

## Detection:
mod2 %>% spread_draws(a0[method]) %>% mutate(val = plogis(a0)) %>% summarise(mean = mean(val), LCI = HDInterval::hdi(val,credMass = 0.95)[1],UCI = HDInterval::hdi(val,credMass = 0.95)[2])
### BF
mod2 %>% spread_draws(g0[method]) %>% mutate(val = plogis(g0)) %>% summarise(mean = mean(val), LCI = HDInterval::hdi(val,credMass = 0.95)[1],UCI = HDInterval::hdi(val,credMass = 0.95)[2])
### Average detection per study in random effect
mod2 %>% spread_draws(a0[method],mu.er[species]) %>% filter(species == 2, method == 2) %>% mutate(val = plogis(a0 + mu.er)) %>% summarise(mean = mean(val), LCI = HDInterval::hdi(val,credMass = 0.95)[1],UCI = HDInterval::hdi(val,credMass = 0.95)[2])
#### BF
mod2 %>% spread_draws(g0[method],mu.er[species]) %>% filter(species == 1, method == 2) %>% mutate(val = plogis(g0 + mu.er)) %>% summarise(mean = mean(val), LCI = HDInterval::hdi(val,credMass = 0.95)[1],UCI = HDInterval::hdi(val,credMass = 0.95)[2])
