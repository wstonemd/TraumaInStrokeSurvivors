# PrepareDataset.R (TraumaInStroke study)
# # 2 independent datasets (New and Old JTDB datasets)
# Load required packages
source("BeforePrepareDataset.R")

options(encoding="UTF-8")

library(mice)
library(future)
library(tidyverse)
library(conflicted)
conflict_prefer("filter", "dplyr")
conflict_prefer("lag", "dplyr")
conflict_prefer("select", "dplyr")

# BLAS / OpenMP single-threaded, set BEFORE any parallel plan so linear-
# algebra threads do not contend with R-level parallelism (mirrors TraumaICU).
suppressPackageStartupMessages(library(RhpcBLASctl))
blas_set_num_threads(1)
omp_set_num_threads(1)
# Bind ranger's own C++ thread pool: mice >=3.16 runs method "rf" on the
# ranger backend, whose default num.threads resolves this environment
# variable. PSOCK worker processes inherit it (and re-set it defensively in
# RunMiChains), so N.cores (10) x ranger threads (2) = 20 = this machine's
# logical CPUs.
Sys.setenv(R_RANGER_NUM_THREADS = "2")


# Load required datasets
load(paste0(datasource2004.loc(),"JTDB2021_SuppFix20260719.RData"))
load(paste0(datasource2004.loc(),"JTDB2021_AIS1998rawFix20220225.RData"))
# Era2: 2025 vintage canonical (injury years 2019-2024). Dropbox stores
# these online-only, so a 0-byte file is an unhydrated placeholder, not
# data — guard before each load, then assert build identity and shape.
.f<-paste0(datasource2025.loc(),"JTDB2025_ReconcileFix20260922.RData")
if(is.na(file.info(.f)$size)||file.info(.f)$size==0)
  stop("Missing or Dropbox placeholder (hydrate first): ",.f)
load(.f)
.f<-paste0(datasource2025.loc(),"JTDB2025_AIS2008raw.RData")
if(is.na(file.info(.f)$size)||file.info(.f)$size==0)
  stop("Missing or Dropbox placeholder (hydrate first): ",.f)
load(.f)
rm(.f)
stopifnot(identical(attr(JTDB2025,"build"),"JTDB2025_ReconcileFix20260922"))
stopifnot(identical(dim(JTDB2025),c(230528L,444L)))

# Build a list of datasets
# For compatibility across the datasets
JTDB<-
  list(
    JTDB2004=
      JTDB2021 %>%
      rename(
        BloodTrans24=BloodTransfusion,
        EP_BloodTrans=EP_BloodTrans24,
        CM_AIDS=CM_HIV) %>%
      mutate(
        UniqueID=as.character(sid),
        seqID=1:nrow(.)),
    JTDB2019=
      JTDB2025 %>%
      rename(
        EtOH=EtOHIntoxicationBeforeInjury,
        CM_UncomplicatedDM=CM_DM) %>%
      mutate(
        seqID=1:nrow(.),
        OnsetYear=as.numeric(format(OnsetDate,"%Y"))))

# Build a list of AIS codes
AISCode<-
  list(
    JTDB2004=AIS1998code.2021,
    JTDB2019=AIS2008code.2025)

# Remove the objects that were no longer required.
rm(datasource2004.loc,datasource2019.loc,datasource2025.loc,JTDB2021,JTDB2025,
   AIS1998code.2021,AIS2008code.2025)

# Build supplement files for the following information.
# Burn codes for AIS1998
# # AIS1998 912XXX for burn.
# # AIS1998 912014 - 912032 for severe burn
# # AIS1998 9192XX for airway burn
# # AIS1998 919202 - 919208 for severe airway burn
# # AIS1998 9194XX for electrical injury
# # AIS1998 919402 - 919404 for severe electrical injury
#
# Burn codes for AIS2008
# #  912XXX for burn.
# #  912014 - 912032 for severe burn
# #  915006 for severe frostbite
# #  9192XX for airway burn
# #  419202 - 419208 for severe airway burn
#
# Ignore AIS code with the first number of 0, which do not contribute to
# determine trauma and burn and have many errors.
AISCodeBurnDefined<-
  list(
    JTDB2004=c(912014:912032,919202:919208,919402:919404),
    JTDB2019=c(912014:912032,915006,419202:419208))
JTDB_AISCode<-
  lapply(
    1:length(AISCode),
    function(i){
      AISCode[[i]] %>%
        transmute(
          UniqueID=.[,1] %>%
            as.character,
          AISCode0=.[,2] %>% 
            `/`(100000) %>%
            floor %in% 0,
          AISCodeBurn=.[,2] %>%
            floor %in% AISCodeBurnDefined[[i]],
          AISseverity=
            round((.[,2]-floor(.[,2]))*10,digits=0)) %>%
        mutate(
          AISCode0=
            (AISseverity %in% c(3:6)) & (AISCode0 %in% T),
          AISCodeBurn=
            (AISseverity %in% c(3:6)) & (AISCodeBurn %in% T),
          AISCodeTrauma=
            (AISseverity %in% c(3:6)) & !((AISCodeBurn %in% T)|(AISCode0 %in% T)))})
rm(AISCode,AISCodeBurnDefined)

ClassifiedIDs<-
  lapply(
    1:length(JTDB_AISCode),
    function(i){
      list(
        JTDB_AISCode[[i]] %>%
          filter(AISCodeBurn) %>% 
          filter(!duplicated(UniqueID)) %>% 
          select(-AISCodeTrauma,-AISCode0,-AISseverity),
        JTDB_AISCode[[i]] %>%
          filter(AISCodeTrauma) %>% 
          filter(!duplicated(UniqueID)) %>% 
          select(-AISCodeBurn,-AISCode0,-AISseverity))})
rm(JTDB_AISCode)

JTDB<-
  lapply(
    1:length(JTDB),
    function(i){
      JTDB[[i]] %>%
        left_join(.,data.frame(ClassifiedIDs[[i]][[1]]),by="UniqueID") %>% 
        left_join(.,data.frame(ClassifiedIDs[[i]][[2]]),by="UniqueID") %>%
        mutate(
          AISCodeBurn=
            replace(AISCodeBurn,is.na(AISCodeBurn)&AISCodeTrauma,F),
          AISCodeTrauma=
            replace(AISCodeTrauma,is.na(AISCodeTrauma)&AISCodeBurn,F))})

# `Mixed` means the patient suffered both trauma and burn.
ListTIS.0<-
  lapply(
    1:length(JTDB),
    function(i){
      JTDB[[i]] %>%
        mutate(
          AISCode=
            factor(
              AISCodeTrauma+AISCodeBurn*2,
              levels=c(1:3),
              labels=c("Trauma","Burn","Mixed"))[drop=T]) %>% 
        select(-AISCodeTrauma,-AISCodeBurn)})
rm(ClassifiedIDs,JTDB)
gc()

IntegrateVars<-
  function(dataset,Strings){
    col_indices<-
      lapply(
        Strings,
        function(pattern){
          grep(pattern,names(dataset))})
    cols_to_check<-
      sort(unique(unlist(col_indices)))
    if(length(cols_to_check)==0){
      stop("No matched variables!")}
    logical_matrix<-
      dataset[,cols_to_check,drop=F]=="Yes"
    is_any_yes<-
      apply(logical_matrix,MARGIN=1,any)
    return(
      factor(is_any_yes,levels=c(F,T),labels=c("No","Yes")))}

# Building dataset
ListNames<-
  lapply(ListTIS.0,names)
ListTIS.0<-
  list(
    # JTDB 2004-2019
    ListTIS.0[[1]] %>%
      mutate(
        # InstituteID
        # Age
        # Gender
        # CM_ variables
        #  All CM_ variables in the dataset should be included in relevant
        #  adjustment model without integration of categories, even though
        #  the set of CM_ variable differed across the dataset.
        # OnsetYear
        # EtOH
        # SI_ variables
        SI_MVAVehicleOccupants=
          IntegrateVars(
            dataset=.,
            Strings=str_subset(ListNames[[1]],"SI_BluntMVACar")),
        SI_MVABike=
          IntegrateVars(
            dataset=.,
            Strings=str_subset(ListNames[[1]],"SI_BluntMVABike")),
        SI_MVABicycle=SI_BluntMVABicycle,
        SI_MVAPedestrian=
          IntegrateVars(
            dataset=.,
            Strings=c("SI_BluntMVAPedestrian","SI_BluntTrain")),
        SI_Fall=
          IntegrateVars(
            dataset=.,
            Strings=c("SI_BluntFallFall","SI_BluntFallStairs")),
        SI_FreeFall=SI_BluntFallFree,
        SI_Machine=
          IntegrateVars(
            dataset=.,
            Strings=str_subset(ListNames[[1]],"SI_BluntMachine")),
        SI_Explosion=
          IntegrateVars(
            dataset=.,
            Strings=str_subset(ListNames[[1]],"Explosion")),
        SI_Crush=
          IntegrateVars(
            dataset=.,
            Strings=str_subset(ListNames[[1]],"SI_BluntPress")),
        SI_Penetrating=
          IntegrateVars(
            dataset=.,
            Strings=str_subset(ListNames[[1]],"SI_Penet")),
        SI_Burn=
          IntegrateVars(
            dataset=.,
            Strings=c("SI_BurnFire","SI_BurnHotwater","SI_BurnChemical",
                      "SI_BurnOther")),
        SI_OtherTrauma=
          IntegrateVars(
            dataset=.,
            Strings=c("SI_BluntObjFalling","SI_BluntSports","SI_BluntOther",
                      "SI_BluntMVAOther")),
        # Ttrauma
        # The value "Other" is regarded as "Other or Mixed"
        # AIS
        MaxAIS_AllValue0=
          (.[,grep("MaxAIS",ListNames[[1]])] %>% rowSums(na.rm=T)) %in% 0) %>%
      mutate(
        MaxAIS1=replace(MaxAIS1,MaxAIS1==9|MaxAIS_AllValue0,NA),
        MaxAIS2=replace(MaxAIS2,MaxAIS2==9|MaxAIS_AllValue0,NA),
        MaxAIS3=replace(MaxAIS3,MaxAIS3==9|MaxAIS_AllValue0,NA),
        MaxAIS4=replace(MaxAIS4,MaxAIS4==9|MaxAIS_AllValue0,NA),
        MaxAIS5=replace(MaxAIS5,MaxAIS5==9|MaxAIS_AllValue0,NA),
        MaxAIS6=replace(MaxAIS6,MaxAIS6==9|MaxAIS_AllValue0,NA),
        MaxAIS7=replace(MaxAIS7,MaxAIS7==9|MaxAIS_AllValue0,NA),
        MaxAIS8=replace(MaxAIS8,MaxAIS8==9|MaxAIS_AllValue0,NA),
        MaxAIS9=replace(MaxAIS9,MaxAIS9==9|MaxAIS_AllValue0,NA),
        # ISS
        # Physiological signs including SBP, DBP, HR, RR, Temp, GCS, JCS
        # Emergency surgery
        OP_AnyCranialSurgery=
          IntegrateVars(
            dataset=.,
            Strings=str_subset(ListNames[[1]],"OP_Cranial")),
        OP_AnyOrthopedicSurgery=
          IntegrateVars(
            dataset=.,
            Strings=str_subset(ListNames[[1]],"OP_Ortho")),
        OP_AnyOtherSurgery=
          IntegrateVars(
            dataset=.,
            Strings=c(str_subset(ListNames[[1]],"OP_Face"),
                      str_subset(ListNames[[1]],"OP_Neck"),
                      str_subset(ListNames[[1]],"OP_Chest"),
                      str_subset(ListNames[[1]],"OP_Abd"),
                      str_subset(ListNames[[1]],"OP_Derma"))),
        # Outcomes
        # Blood transfusion
        BloodTransfusion=
          IntegrateVars(
            dataset=.,
            Strings=c("BloodTrans24","EP_BloodTrans")),
        # Mortality
        ERMortality=
          factor(c(1,1,2,1)[Ward],labels=c("Survived","Died")),
        HospitalMortality=
          factor(c(1,1,2,1)[DischargeTo],labels=c("Survived","Died"))) %>%
      select(
        # Fixed-effect covariates
        # # Attributable data
        Age,Gender,
        # # Comorbidities
        CM_CHD,CM_CHF,CM_HT,CM_Stroke,CM_OthCardio,CM_Psy,CM_Dementia,
        CM_OthNeuro,CM_BA,CM_COPD,CM_OthLung,CM_PeptUlc,CM_IBD,CM_CH,CM_LC,
        CM_OthDigest,CM_DM,CM_OthEndo,CM_CRF,CM_Malig,CM_Hemat,CM_AIDS,
        CM_Steroid,CM_Immuno,CM_AntiCoag,CM_Obese,CM_Preg,CM_Oth,
        # # Situation of Trauma,
        EtOH,
        SI_MVAVehicleOccupants,SI_MVABike,SI_MVABicycle,SI_MVAPedestrian,
        SI_Fall,SI_FreeFall,SI_Machine,SI_Explosion,SI_Crush,SI_Penetrating,
        SI_Burn,SI_OtherTrauma,
        # Mechanism of Trauma
        Ttrauma,
        # Anatomical trauma severity
        MaxAIS1,MaxAIS2,MaxAIS3,MaxAIS4,MaxAIS5,MaxAIS6,MaxAIS7,MaxAIS8,MaxAIS9,
        ISS,
        # Physiological trauma severity
        SBP,DBP,HR,RR,Temp,GCS,JCS,
        # Mediator variables
        OP_AnyCranialSurgery,OP_AnyOrthopedicSurgery,OP_AnyOtherSurgery,
        BloodTransfusion,
        # Outcomes
        HospitalStay,
        ERMortality,HospitalMortality,
        # Variables only used for MI
        AISCode,
        # random-effect covariates
        InstituteID,OnsetYear),
    ListTIS.0[[2]] %>%
      mutate(
        # Age, Gender
        # # Comorbidities
        
        # CM_ variables
        # All CM_ variables in the dataset should be included in relevant
        # adjustment model, even though the set of CM_ variable differed across
        # the dataset.
        CM_Stroke=
          IntegrateVars(
            dataset=.,
            Strings=c("CM_Stroke","CM_HemiplegiaParaplegia")),
        # EtOH
        SI_MVAVehicleOccupants=
          IntegrateVars(
            dataset=.,
            Strings=c(str_subset(ListNames[[2]],"MT_MVACar"),
                      "MT_TrainOnBoard")),
        SI_MVABike=
          IntegrateVars(
            dataset=.,
            Strings=str_subset(ListNames[[2]],"MT_MVABike")),
        SI_MVABicycle=MT_MVABicycle,
        SI_MVAPedestrian=
          IntegrateVars(
            dataset=.,
            Strings=c("MT_MVAPedestrian","MT_TrainStrikes")),
        SI_Fall=
          IntegrateVars(
            dataset=.,
            Strings=c("MT_FallStair","MT_FallGround")),
        SI_FreeFall=MT_FallFree,
        SI_Machine=
          IntegrateVars(
            dataset=.,
            Strings=str_subset(ListNames[[2]],"MT_Machinery")),
        SI_Explosion=
          IntegrateVars(
            dataset=.,
            Strings=str_subset(ListNames[[2]],"Explosion")),
        SI_Crush=
          IntegrateVars(
            dataset=.,
            Strings=c(str_subset(ListNames[[2]],"MT_Crush"),
                      "MT_OtherLandSlide")),
        SI_Penetrating=
          IntegrateVars(
            dataset=.,
            Strings=c("MT_ForceStab","MT_GunshotGun","MT_GunshotShotgun",
                      "MT_ForceImpalement")),
        SI_Burn=
          IntegrateVars(
            dataset=.,
            Strings=str_subset(ListNames[[2]],"MT_Burn")),
        SI_OtherTrauma=
          IntegrateVars(
            dataset=.,
            Strings=c("MT_ForceObjectFlying","MT_ForceObjectStatic",
                      "MT_OtherOther","MT_MVAOther",
                      "MT_ForcePersonPhysicalAssault",
                      "MT_ForcePersonBluntObject","MT_ForceAnimalByte",
                      "MT_ForcePersonSexualAssault","MT_ForceOther",
                      "MT_OtherOtherDisaster")),
        Ttrauma=MechanismTrauma,
        # The value "Mixed" and "Other" is regarded as "Other", after MI.
        # AIS & ISS
        MaxAIS_AllValue0=
          (.[,grep("MaxISS2008",ListNames[[2]])] %>% rowSums(na.rm=T)) %in% 0) %>%
      mutate(
        MaxAIS1=replace(MaxISS2008_Region1,MaxISS2008_Region1==9|MaxAIS_AllValue0,NA),
        MaxAIS2=replace(MaxISS2008_Region2,MaxISS2008_Region2==9|MaxAIS_AllValue0,NA),
        MaxAIS3=replace(MaxISS2008_Region3,MaxISS2008_Region3==9|MaxAIS_AllValue0,NA),
        MaxAIS4=replace(MaxISS2008_Region4,MaxISS2008_Region4==9|MaxAIS_AllValue0,NA),
        MaxAIS5=replace(MaxISS2008_Region5,MaxISS2008_Region5==9|MaxAIS_AllValue0,NA),
        MaxAIS6=replace(MaxISS2008_Region6,MaxISS2008_Region6==9|MaxAIS_AllValue0,NA),
        MaxAIS7=replace(MaxISS2008_Region7,MaxISS2008_Region7==9|MaxAIS_AllValue0,NA),
        MaxAIS8=replace(MaxISS2008_Region8,MaxISS2008_Region8==9|MaxAIS_AllValue0,NA),
        MaxAIS9=replace(MaxISS2008_Region9,MaxISS2008_Region9==9|MaxAIS_AllValue0,NA),
        # ISS
        ISS=ISS2008,
        RR=ArrivalRR,
        SBP=ArrivalSBP,
        DBP=ArrivalDBP,
        HR=ArrivalHR,
        Temp=ArrivalBT,
        GCS=ArrivalGCS,
        JCS=as.numeric(ArrivalJCS)-1,
        # Mediator variables
        # Emergency surgery
        OP_AnyCranialSurgery=SP_HeadSurgery,
        OP_AnyOrthopedicSurgery=SP_LimbPelvicSpinalSurgery,
        # Rebuilt from the five fully-populated region-level surgery
        # flags only. The SP_*_Detail_* sub-items are deliberately
        # dropped: the new Era2 core records them as skip-logic NA
        # (NA for every non-surgery row), which under IntegrateVars()'s
        # any()/na.rm=FALSE rule collapsed the entire "No" stratum to NA.
        # DamageControl is excluded as a cross-discipline flag, not a
        # body-region surgery. Note the abdomen flag stem is "Abdominal"
        # (SP_AbdominalSurgery), not "Abdomen".
        OP_AnyOtherSurgery=
          IntegrateVars(
            dataset=.,
            Strings=c("SP_FaceSurgery","SP_NeckSurgery","SP_ChestSurgery",
                      "SP_AbdominalSurgery","SP_SurfaceSurgery")),
        # Outcomes
        # Blood transfusion
        BloodTransfusion=BloodTransfusion24h,
        HospitalStay=HospitalizedDays,
        # Mortality
        ERMortality=
          factor(c(1,1,2,1)[OutcomeER],labels=c("Survived","Died")),
        HospitalMortality=OutcomeHospital
        ) %>%
      select(
        # Fixed-effect covariates
        # # Attributable data
        Age,Gender,
        # # Comorbidities
        CM_CHD,CM_CHF,CM_PAD,CM_Stroke,CM_Dementia,CM_ChronicLungDis,
        CM_CollagenDis,CM_PeptUlc,CM_MildLiverDis,CM_ModerateLiverDis,
        CM_UncomplicatedDM,CM_AdvancedDM,CM_ModerateSevereKidneyDisease,CM_Malig,
        CM_MetastaticMalig,CM_Leukemia,CM_LymphomaMM,CM_AIDS,CM_AntiThromb,
        # Situation
        EtOH,SI_MVAVehicleOccupants,SI_MVABike,SI_MVABicycle,SI_MVAPedestrian,
        SI_Fall,SI_FreeFall,SI_Machine,SI_Explosion,SI_Crush,SI_Penetrating,
        SI_Burn,SI_OtherTrauma,
        # Trauma mechanism
        Ttrauma,
        # Anatomical trauma severity
        MaxAIS1,MaxAIS2,MaxAIS3,MaxAIS4,MaxAIS5,MaxAIS6,MaxAIS7,MaxAIS8,MaxAIS9,
        ISS,
        # Physiological trauma severity
        SBP,DBP,HR,RR,Temp,GCS,JCS,
        # Mediator variables
        OP_AnyCranialSurgery,OP_AnyOrthopedicSurgery,OP_AnyOtherSurgery,
        BloodTransfusion,
        # Random-effect covariates
        # InstituteID
        # OnsetYear
        # Outcomes
        HospitalStay,
        ERMortality,HospitalMortality,AISCode,
        # random-effect covariates
        InstituteID,OnsetYear
      ))
rm(ListNames,IntegrateVars)
names(ListTIS.0)<-
  c("JTDB_2004-2019","JTDB_2019-2024")

# Outlier removal
UnsurvivableInjuryEstimate<-
  function(data){
    return(
      rowMeans(
        sapply(
          grep("MaxAIS",names(data)),
          function(i){data[,i] %in% 6}))>0)}
PairedOutlierRemoval<-
  function(data,x,y){
    .formula<-
      as.formula(paste(y, "~", x))
    return(
      as.numeric(
        names(
          car::outlierTest(
            MASS::rlm(
              .formula,
              data=data,
              maxit=200,
              method="M"),
            n.max=Inf)$p)))}

# Manipulating AIS code to resolve those inconsistensies  (what is `those`?`) with the outcome is
# almost impossible because this manipulation unavoidably induces another
# inconsistencies with the ISS. We therefore defined that the AIS and ISS
# scores are given to be unmodifireble in this analysis.

List.year_range<-
  list(
    c(2004:2019),
    c(2019:2024))


#
# Coding in progress.
# Jul 26, 2025.
# Assess the rule for theoretical outlier removal.
# # RR
# # Temp
# # Use the code for sensitivity analysis in the future.
# Unused codes were stored in Reserved.R.
#

ListTIS.1<-
  lapply(
    1:length(ListTIS.0),
    function(N.df){
      ListTIS.0[[N.df]] %>%
        # Length-of-stay convention harmonization (both eras).
        # Upstream HospitalStay is bed-days (same-day admit/discharge = 0;
        # Era1 20260719 and Era2 HospitalizedDays now share this rule).
        # TIS uses calendar-days: the ER visit itself counts as day 1, so
        # add 1 (same-day 0 -> 1). Raw-error negatives are dropped to NA
        # BEFORE the +1 to guarantee >= 1.
        # This is why the downstream `HospitalStay<1` filter, the
        # HospitalFreeDays formula, and the `>2` rule need no change.
        mutate(
          HospitalStay=
            replace(HospitalStay,(HospitalStay<0) %in% T,NA),
          HospitalStay=HospitalStay+1) %>%
        mutate(
          UnsurvivableInjury=UnsurvivableInjuryEstimate(.)) %>%
        mutate(
          Removal.OnsetYear=
            !(OnsetYear %in% List.year_range[[N.df]]),
          Removal.Age=
            (Age>120) %in% T,
          Removal.RR=
            ((RR>60) %in% T),
          Removal.SBP=
            ((SBP<DBP) %in% T)|((SBP<0) %in% T)|
            ((SBP>300) %in% T)|((HR==0&SBP>0) %in% T),
          Removal.DBP=
            ((SBP<DBP) %in% T)|((DBP<0) %in% T)|
            ((DBP>300) %in% T)|((HR==0&DBP>0) %in% T),
          Removal.HR=
            ((HR==0&SBP>0) %in% T)|((HR==0&DBP>0) %in% T),
          Removal.Temp=
            ((Temp<20) %in% T)|((Temp>45) %in% T),
          Removal.HospitalMortality=
            ((ERMortality=="Died"|UnsurvivableInjury)&
               HospitalMortality=="Survived") %in% T,
          # Hospital stay longer than 1 year has higher likelihood of
          # misregistration or clinically non-important reasons.
          # NA (OutcomeER missing) means not removed — explicit.
          Removal.HospitalStay=
            (((HospitalStay<1) %in% T)|((HospitalStay>365) %in% T)|
            ((ERMortality=="Died")&(HospitalStay>2) %in% T)) %in% T) %>%
        mutate(
          OnsetYear=
            replace(
              OnsetYear,
              Removal.OnsetYear,
              NA),
          Age=
            replace(
              Age,
              Removal.Age,
              NA),
          ISS=
            replace(
              ISS,
              UnsurvivableInjury,
              75),
          RR=
            replace(
              RR,
              Removal.RR,
              NA),
          SBP=
            replace(
              SBP,
              Removal.SBP,
              NA),
          DBP=
            replace(
              DBP,
              Removal.DBP,
              NA),
          HR=
            replace(
              HR,
              Removal.HR,
              NA),
          Temp=
            replace(
              Temp,
              Removal.Temp,
              NA),
          # Reconciliation rule for mortality inconsistencies:
          # JTDB records death via three variables — Unsurvivable Injury
          # (AIS code 6), ER mortality, and in-hospital mortality. Some records
          # contain logically inconsistent combinations (e.g. Unsurvivable Injury
          # or ER death, yet discharged alive). When such inconsistencies occur,
          # we HARDCODE the temporally LATER variable (HospitalMortality) to
          # "Died" rather than passing it through multiple imputation. The
          # earlier or more authoritative variable (ERMortality / Unsurvivable
          # Injury) already establishes death as a logical certainty, so MI
          # would inject noise into a determined quantity. An earlier version
          # of this script NA-ed HospitalMortality and let the imputer fill it
          # in; the current version bypasses the imputer for these records.
          HospitalMortality=
            replace(
              HospitalMortality,
              Removal.HospitalMortality,
              "Died"),
          HospitalStay=
            replace(
              HospitalStay,
              Removal.HospitalStay,
              NA)) %>%
        mutate(
          InstituteID=
            factor(InstituteID),
          GCS=
            replace(
              GCS,
              PairedOutlierRemoval(.,"GCS","JCS"),
              NA),
          JCS=
            replace(
              JCS,
              PairedOutlierRemoval(.,"GCS","JCS"),
              NA)) %>% 
        select(
          -Removal.OnsetYear,-Removal.Age,-UnsurvivableInjury,-Removal.RR,
          -Removal.SBP,-Removal.DBP,-Removal.HR,-Removal.Temp,
          -Removal.HospitalMortality,-Removal.HospitalStay)})
names(ListTIS.1)<-
  c("JTDB_2004-2019","JTDB_2019-2024")
rm(List.year_range,UnsurvivableInjuryEstimate,PairedOutlierRemoval)

# Multiple imputation
# Helper functions for the facility-year-constrained RF imputation of
# OnsetYear (build_facility_year_lookup, make_rf_year_constrained).
# TIS policy: facilities are never dropped for OnsetYear (see the era-wide
# fallback inside functions_mi.R).
source("functions_mi.R")

ignore_vars<-character(0)
# defaults; a wrapper may pre-set these before source()
if(!exists("N.impute")) N.impute<-2
if(!exists("N.iteration")) N.iteration<-2
N.cores<-10
# Fallback threshold for the facility-year-constrained OnsetYear imputation.
# NOTE: 5 is a PROVISIONAL value inherited from TraumaICU, not yet validated.
MI.min_donors<-5
# --- Era selector (Era2-only migration support) -----------------------
# 1:2 (default) = impute both eras here (full-run behaviour).
# 2             = impute Era2 only; the Era1 imputations are REUSED from
#                 the DeepOcean production run (MICE-PROD-ERA1-6b19) and
#                 bound into the checkpoint below. N.impute may be at most
#                 the m of the reuse file (asserted at bind time; the m=30
#                 production bind therefore needs N.impute<-30).
if(!exists("MI.eras_to_run")) MI.eras_to_run<-1:2
# Era1 reuse source (read only when era 1 is not in MI.eras_to_run): the
# COMPLETED datasets saved by MiceProdEra1.R (object ListTIS2.era1).
MI.era1.completed<-"TraumaInStroke_Era1Completed20260827_m30i30.RData"
# Per-imputation seed scheme (MICE-DIAG-4b71): imputation m runs as its own
# mice(m=1, seed=MI.seed.base+m-1) chain in BOTH eras, so imputations 1..10
# use 20260821..20260830 and imputations 11+ continue the same arithmetic
# when later waves are ibind()ed. Reproducibility is per chain: each chain's
# RNG stream depends only on its own seed, never on worker assignment.
MI.seed.base<-20260821

# Per-era log of facilities that fall back (< MI.min_donors observed
# OnsetYear donors); determined deterministically from observed data.
MI.fallback.log<-list()
# Run log (a record, not a trace: a handful of lines per barrier).
# One log file per checkpoint date, under logs/ on data.loc() (Dropbox).
# Suffix derives from the run parameters so a production run can never
# save under a development "_m2i2" name; the date stays literal.
MI.checkpoint<-sprintf("TraumaInStroke_DatasetPrep20260924_m%di%d.RData",
                       N.impute,N.iteration)
MI.log.file<-paste0(logs.loc(),"mice_20260924.log")

# Per-era mice configuration (predictor matrix, methods, OnsetYear closure);
# formerly inlined here, now BuildMiSetup() in functions_mi.R so the chain
# engine and diagnostic drivers share one implementation.
MI.setups<-
  lapply(
    1:length(ListTIS.1),
    function(N.df){
      BuildMiSetup(
        ListTIS.1[[N.df]],
        era.name=names(ListTIS.1)[N.df],
        min_donors=MI.min_donors,
        ignore_vars=ignore_vars)})
for (N.df in 1:length(ListTIS.1)){
  MI.fallback.log[[names(ListTIS.1)[N.df]]]<-
    MI.setups[[N.df]]$fallback_log
  # Mirror the fallback facts into the run log: per facility, the observed
  # donor count and the number of rows the era-wide RF fallback will impute.
  LogLine(
    MI.log.file,
    sprintf(
      "[%s] fallback: %d facilities < %d donors%s",
      names(ListTIS.1)[N.df],
      nrow(MI.setups[[N.df]]$fallback_log),MI.min_donors,
      if(nrow(MI.setups[[N.df]]$fallback_log)>0){
        paste0(
          " -- ",
          paste0(
            MI.setups[[N.df]]$fallback_log$InstituteID,
            "(donors=",MI.setups[[N.df]]$fallback_log$n_obs,
            ",rows=",
            vapply(
              MI.setups[[N.df]]$fallback_log$InstituteID,
              function(.id){
                sum(
                  is.na(ListTIS.1[[N.df]]$OnsetYear)&
                    as.character(ListTIS.1[[N.df]]$InstituteID)==
                    as.character(.id))},
              integer(1)),
            ")",collapse=", "))
      }else{""}))
}

# Per-imputation chains (RunMiChains, functions_mi.R): each imputation is its
# own mice(m=1, seed=MI.seed.base+m-1) chain, advanced one iteration at a
# time in lockstep barriers on a PSOCK pool, state saved every iteration
# (resumable via mice.mids()), recombined per era with ibind().
# Only the eras in MI.eras_to_run are run. NOTE: chain tags (eraK_impXX)
# follow POSITION in the subset passed to RunMiChains, not the true era
# index, so the state/heartbeat/wave directories carry a selector tag —
# different era selections must never share resumable state.
# The tag must change with every source build: resumable state and wave
# files are keyed on it, and functions_mi.R resumes / skips silently.
MI.run.tag<-paste0("eras",paste(MI.eras_to_run,collapse=""),"_20260924")
MI.state.dir<-paste0("scratch/mice_state_",MI.run.tag)
MI.hb.dir<-paste0("scratch/mice_hb_",MI.run.tag)
MI.wave.dir<-paste0(data.loc(),"mice_chains_",MI.run.tag,"/")
LogLine(
  MI.log.file,
  sprintf(
    "chain engine start: eras=%s n.workers=%d m=%d maxit=%d seed.base=%d ranger_threads=%s",
    paste(MI.eras_to_run,collapse=","),N.cores,N.impute,N.iteration,
    MI.seed.base,Sys.getenv("R_RANGER_NUM_THREADS")))
MI.timing<-system.time({
  List.imp.mids.run<-
    RunMiChains(
      setups=MI.setups[MI.eras_to_run],
      m=N.impute,
      maxit=N.iteration,
      n.workers=N.cores,
      seed.base=MI.seed.base,
      wave.every=5,
      state.dir=MI.state.dir,
      hb.dir=MI.hb.dir,
      wave.dir=MI.wave.dir,
      log.file=MI.log.file)})
LogLine(
  MI.log.file,
  sprintf(
    "chain engine end: elapsed=%.1fs (user=%.1fs, system=%.1fs)",
    MI.timing["elapsed"],MI.timing["user.self"],MI.timing["sys.self"]))
if(any(vapply(List.imp.mids.run,is.null,logical(1))))
  stop("chain engine returned incomplete era(s); relaunch to resume ",
       "(state in ",MI.state.dir,")")
# Map the subset back to the true era slots.
List.imp.mids<-vector("list",length(ListTIS.1))
List.imp.mids[MI.eras_to_run]<-List.imp.mids.run
rm(List.imp.mids.run)

# Save the RAW per-era mids to data.loc(), not just the completed datasets:
# mice.mids() can extend the chains if maxit proves insufficient, and
# convergence can be re-examined from the stored chainMean/chainVar.
for (N.df in MI.eras_to_run){
  mids_object<-List.imp.mids[[N.df]]
  save(
    mids_object,
    file=paste0(
      data.loc(),
      sub(
        "DatasetPrep(\\d+)_m",
        paste0("MIDS\\1_era",N.df,"_m"),
        MI.checkpoint)))
}
rm(mids_object)

ListTIS.2<-vector("list",length(ListTIS.1))
for (N.df in MI.eras_to_run){
  ListTIS.2[[N.df]]<-
    lapply(
      1:N.impute,
      function(N.id){
        mice::complete(List.imp.mids[[N.df]],N.id)})}
for (N.df in setdiff(seq_along(ListTIS.1),MI.eras_to_run)){
  # Reuse the production imputations for this era (Era1). The file holds
  # the COMPLETED datasets (MiceProdEra1.R object ListTIS2.era1), not the
  # mids; the object name is introspected rather than assumed. This era's
  # fallback log is already in MI.fallback.log via MI.setups above.
  .f<-paste0(data.loc(),MI.era1.completed)
  if(is.na(file.info(.f)$size)||file.info(.f)$size==0)
    stop("Era1 completed-datasets file missing or Dropbox placeholder: ",.f)
  .env<-new.env()
  .obj<-load(.f,envir=.env)
  stopifnot(length(.obj)==1)
  .lst<-get(.obj,.env)
  stopifnot(is.list(.lst),length(.lst)>=N.impute)
  if(length(.lst)>N.impute)
    message("Era1 reuse: using first ",N.impute," of ",length(.lst),
            " production imputations")
  .lst<-.lst[seq_len(N.impute)]
  stopifnot(nrow(.lst[[1]])==nrow(ListTIS.1[[N.df]]))
  # Row-identity guard: ListTIS.1 carries no UniqueID (dropped by the
  # select), so compare Age and InstituteID instead. Imputed cells differ
  # from ListTIS.1 by construction, so compare only cells OBSERVED there.
  .obsA<-!is.na(ListTIS.1[[N.df]]$Age)
  stopifnot(identical(.lst[[1]]$Age[.obsA],ListTIS.1[[N.df]]$Age[.obsA]))
  .obsI<-!is.na(ListTIS.1[[N.df]]$InstituteID)
  stopifnot(
    identical(
      as.character(.lst[[1]]$InstituteID)[.obsI],
      as.character(ListTIS.1[[N.df]]$InstituteID)[.obsI]))
  ListTIS.2[[N.df]]<-lapply(.lst,as.data.frame)
  rm(.env,.lst,.obj,.f,.obsA,.obsI)}
rm(List.imp.mids)
gc()

save(
  ListTIS.0,
  ListTIS.1,
  ListTIS.2,
  N.impute,
  MI.fallback.log,
    file=paste(
      data.loc(),
      MI.checkpoint,
      sep=""))
LogLine(
  MI.log.file,
  sprintf(
    "checkpoint saved: %s (%.1f MB)",
    MI.checkpoint,
    file.info(paste0(data.loc(),MI.checkpoint))$size/2^20))

# --------------------------------------
# Final check with GitHub integration
# Aug 14, 2025
# --------------------------------------

