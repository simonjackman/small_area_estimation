########################################################
## make 2022 vote weighting targets at CED level
##
## simon jackman
## simonjackman@sydney.edu.au
##
## 2023-12-18 12:48:30.058317
########################################################

library(tidyverse)
library(here)

## CED political variables
fp <- read_csv(
  file = url(
    "https://results.aec.gov.au/27966/Website/Downloads/HouseFirstPrefsByCandidateByVoteTypeDownload-27966.csv"
  ),
  skip = 1
) %>%
  select(
    StateAb,
    DivisionNm,
    Surname,
    GivenNm,
    PartyAb,
    BallotPosition,
    Elected,
    HistoricElected,
    TotalVotes
  ) %>%
  mutate(PartyAb = if_else(is.na(PartyAb),"INF",PartyAb)) %>%
  mutate(TotalVotes = if_else(is.na(TotalVotes),0,TotalVotes)) %>%
  group_by(DivisionNm,PartyAb) %>%
  summarise(TotalVotes = sum(TotalVotes),
            StateAb = StateAb[1],
            HistoricElected = HistoricElected[1],
            BallotPosition = BallotPosition[1]) %>%
  ungroup()

fp_per <- fp %>%
  group_by(DivisionNm) %>%
  mutate(per = if_else(
    BallotPosition == 999,
    TotalVotes / sum(TotalVotes) * 100,
    TotalVotes / sum(TotalVotes[BallotPosition != 999]) * 100
  )) %>%
  ungroup() %>%
  pivot_wider(id_cols = c("StateAb","DivisionNm"),
              names_from = "PartyAb",
              values_from = c("per","BallotPosition","HistoricElected")) %>%
  mutate(across(starts_with("HistoricElected"), ~ as.numeric(.x=="Y" & !is.na(.x)))) %>%
  mutate(across(starts_with("per"), ~replace_na(.x,0)))

fp_votes <- fp %>%
  pivot_wider(id_cols = c("StateAb","DivisionNm"),
              names_from = "PartyAb",
              values_from = c("TotalVotes","BallotPosition","HistoricElected")) %>%
  mutate(across(starts_with("HistoricElected"), ~ as.numeric(.x=="Y" & !is.na(.x)))) %>%
  mutate(across(starts_with("TotalVotes"), ~replace_na(.x,0))) %>%
  rowwise() %>%
  mutate(TotalVotes = sum(c_across(starts_with("TotalVotes_"))) - TotalVotes_INF) %>%
  ungroup() %>%
  rename_with(.cols = starts_with("TotalVotes_"), ~ gsub(pattern="^TotalVotes_",replacement="",x=.x))

turnout <- read_csv(
  file = url(
    "https://results.aec.gov.au/27966/Website/Downloads/HouseTurnoutByDivisionDownload-27966.csv"
  ),
  skip = 1
)

## 2022 election enrolment statistics
enrolment <- read_csv(
  file = url(
    "https://results.aec.gov.au/27966/Website/Downloads/GeneralEnrolmentByDivisionDownload-27966.csv"
  ),
  skip = 1
) %>%
  rename(state = StateAb,
         Division = DivisionNm,
         enrolment = Enrolment) %>%
  mutate(
    Division = str_to_title(Division),
    Division = gsub(Division,
                    pattern = "Mc([a-z])",
                    replacement = "Mc\\U\\1",
                    perl = TRUE),
    Division = if_else(Division == "O'connor",
                       "O'Connor",
                       Division)
  ) %>%
  select(state,Division,enrolment)

tpp <- read_csv(
  file = url(
    "https://results.aec.gov.au/27966/Website/Downloads/HouseTppByDivisionDownload-27966.csv"
  ),
  skip = 1
) %>%
  select(DivisionNm,
         alp_tpp_per = `Australian Labor Party Percentage`)

ced_labels <- readxl::read_xlsx(
  here(
    "common_data/Census/2021/CED/2021_GCP_CED_for_AUS_short-header/Metadata/2021Census_geog_desc_1st_and_2nd_release.xlsx"
  ),
  sheet = "2021_ASGS_Non_ABS_Structures") %>%
  rename(CED_CODE_2021 = Census_Code_2021, div_nm = Census_Name_2021) %>%
  filter(grepl("^CED", CED_CODE_2021))

aec_data <- purrr::reduce(
  list(
    fp_per,
    tpp,
    turnout %>%
      select(DivisionNm,Turnout),
    enrolment %>%
      rename(DivisionNm = Division),
    ced_labels %>%
      filter(div_nm != "Australia") %>%
      select(CED_CODE_2021, DivisionNm = div_nm, area = `Area sqkm`) %>%
      mutate(log_area = log(area)) %>%
      select(-area)
  ),
  left_join,
  by = "DivisionNm") %>%
  mutate(TurnoutPercentage = Turnout/enrolment*100) %>%
  select(-state) %>%
  rename(state=StateAb,Division=DivisionNm)

save("aec_data",
     file = here("common_data/elections/aec/2022/ced_results.RData"))

load(
  here(
    "common_data/elections/aec/DivisionalEnrolment/enrolment_current.RData"
  ),
  verbose = TRUE
)

enrolment_rates <- read_csv(
  file =
    here(
      "common_data/elections/aec/DivisionalEnrolment/2023-12-div-enrol-rate.csv"
    )
) %>%
  mutate(
    enrolment_rate_actual =
      case_match(
        Enrolment_Rate,
        "98% or over" ~ .99,
        "95% to less than 98%" ~ .97,
        "90% to less than 95%" ~ .94,
        "85% to less than 90%" ~ .87,
        "80% to less than 85%" ~ .83,
        "75% to less than 80%" ~ .775
      ),
    lower =
      case_match(
        Enrolment_Rate,
        "98% or over" ~  .98,
        "95% to less than 98%" ~ .95,
        "90% to less than 95%" ~ .90,
        "85% to less than 90%" ~ .85,
        "80% to less than 85%" ~ .80,
        "75% to less than 80%" ~ .75
      ),
    upper =
      case_match(
        Enrolment_Rate,
        "98% or over" ~  1,
        "95% to less than 98%" ~ .98,
        "90% to less than 95%" ~ .95,
        "85% to less than 90%" ~ .90,
        "80% to less than 85%" ~ .85,
        "75% to less than 80%" ~ .80
      )
  ) %>%
  rename(state = State)

vote_long <- fp %>%
  select(state = StateAb,
         Division = DivisionNm,
         j = PartyAb,
         n = TotalVotes) %>%
  mutate(
    vote_2022 = case_match(
      j,
      "ALP" ~ "ALP",
      "GRN" ~ "GRN",
      "LP" ~ "Coalition",
      "NP" ~ "Coalition",
      "LNP" ~ "Coalition",
      "CLP" ~ "Coalition",
      "UAPP" ~ "UAP",
      "ON" ~ "ON",
      "IND" ~ "IND",
      "INF" ~ "INF",
      .default = "OTH"
    )
  ) %>%
  select(-j) %>%
  group_by(state,Division,vote_2022) %>%
  summarise(n = sum(n)) %>%
  ungroup() %>%
  pivot_wider(
    id_cols = c("state","Division"),
    names_from = "vote_2022",
    values_from = "n",
    values_fill = 0) %>%
  left_join(
    turnout %>%
      select(state = StateAb,
             Division = DivisionNm,
             Turnout),
    by = c("state","Division")
  ) %>%
  left_join(
    enrolment,
    by = c("state","Division")
  ) %>%
  left_join(
    enrolment_current,
    by = c("state","Division")
  ) %>%
  left_join(
    enrolment_rates %>%
      select(-Enrolment_Rate),
    by = c("state","Division")
  )

## allocate informals proportionally among actuals
vote_long <- vote_long %>%
  mutate(
    Eligible_Current = Enrolment_Current/enrolment_rate_actual,
    adj = 1 + INF/(Turnout - INF),
    across(.cols = c("ALP","Coalition","GRN","IND","UAP","ON","OTH"),
           ~ .x*adj,
           .names = "{.col}_adj"
    ),
    NV_adj = Enrolment_Current - Turnout)

vote_long %>%
  summarise(
    enrolled_current = sum(Enrolment_Current),
    eligible_current = sum(Eligible_Current),
    .by = state) %>%
  mutate(rate = enrolled_current/eligible_current*100)

## estimated eligibles from constraint implied by AEC state eligible estimates
obj_function <- function(parms,obj,target){
  estimated_eligible <- obj$Enrolment_Current/parms
  out <- abs(sum(estimated_eligible) - target)
  return(out)
}

## insert numbers from
## https://www.aec.gov.au/Enrolling_to_vote/Enrolment_stats/national/2023.htm
target <- tribble(
  ~state, ~target,
  "NSW", 5592298,
  "VIC", 4486454,
  "QLD", 3644827,
  "WA", 1832076,
  "SA", 1298705,
  "TAS", 407691,
  "ACT", 317309,
  "NT", 153615
)

optim_state <- function(theState){
  obj <- vote_long %>%
    filter(state==theState) %>%
    arrange(Division)
  ##print(obj)

  p0 <- enrolment_rates %>% filter(state==theState) %>% arrange(Division)
  ##print(p0 %>% select(state,Division,enrolment_rate_actual,lower,upper))
  z <- optim(par = p0$enrolment_rate_actual,
             obj = obj,
             target = target %>% filter(state==theState) %>% pull(target),
             lower = p0$lower,
             upper = p0$upper,
             method = "L-BFGS-B",
             fn = obj_function,
             hessian = FALSE)

  obj <- obj %>%
    mutate(enrolment_rate_estimated = z$par,
           Eligible_estimated = Enrolment_Current/enrolment_rate_estimated)

  return(obj)
}

vote_long <- target %>%
  mutate(out = map(state,optim_state)) %>%
  select(-state,-target) %>%
  unnest(out)

save("vote_long",
     file =
       here(
         "common_data/elections/aec/2022/vote_long.RData"
       )
)


## dump state level estimates
vote_long %>%
  group_by(state) %>%
  summarise(
    across(
      ends_with("_adj") |
        Enrolment_Current,
      sum)
    ) %>%
  ungroup() %>%
  pivot_longer(
    cols = where(is.double),
    names_to = "vote_2022",
    values_to = "n") %>%
  write_csv(file="~/Downloads/vote_2022_state.csv")
