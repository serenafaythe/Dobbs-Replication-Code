# Each section can be run independently from previous sections
  # Run all library calls before attempting to run any section

# required libraries:
library(rentrez)
library(xml2)
library(tidyverse)
library(tidytext)
library(stm)
library(textstem)
library(stopwords)
library(quanteda)

# data collection -----

# DO NOT RUN WITHOUT PERSONAL API KEY
# requires api key to get 10 results per second, otherwise 3

  set_entrez_key(Sys.getenv("ENTREZ_KEY")) # set api key

  # Women's health search terms
  base_query <- '("Women\'s Health"[MeSH] OR "Contraception"[MeSH] 
  OR "Abortion, Induced"[MeSH] OR "Menopause"[MeSH]
  OR "Pregnancy Complications"[MeSH] OR "Reproductive Health"[MeSH]
  OR "birth control"[Title/Abstract] OR "miscarriage"[Title/Abstract])
  AND ("United States"[Affiliation] OR "USA"[Affiliation])
  AND hasabstract AND English[lang]'

# function to get PubMed id numbers containing terms
# returns a warning if more than 10k results
  get_pmids <- function(start, end) {
    q <- sprintf('(%s) AND ("%s"[PDAT] : "%s"[PDAT])', base_query, start, end)
    res <- entrez_search(db = "pubmed", term = q, retmax = 10000)
    if (res$count > 10000) warning("Over 10k results for ", start, # warning
                                   ": split into smaller windows")
    tibble(pmid = res$ids, window = start)
  }

# function to parse articles for data
  parse_articles <- function(ids) {
    raw  <- entrez_fetch( #fetch articles with collected pmids
      db = "pubmed", id = ids, rettype = "xml", parsed = FALSE)
    doc  <- xml2::read_xml(raw)
    arts <- xml2::xml_find_all(doc, "//PubmedArticle") # collect articles
    purrr::map_dfr(arts, function(a) { # map article details
      tibble::tibble(
        pmid        = xml2::xml_text(x =
          xml2::xml_find_first(a, ".//MedlineCitation/PMID")),
        title       = xml2::xml_text(
          xml2::xml_find_first(a, ".//ArticleTitle")),
        abstract    = paste(xml2::xml_text(
          xml2::xml_find_all(a, ".//Abstract/AbstractText")), collapse = " "),
        year        = xml2::xml_text(
          xml2::xml_find_first(a, ".//Article/Journal/JournalIssue/PubDate/Year")),
        month       = xml2::xml_text(
          xml2::xml_find_first(a, ".//Article/Journal/JournalIssue/PubDate/Month")),
        journal     = xml2::xml_text(
          xml2::xml_find_first(a, ".//Article/Journal/Title")),
        first_affil = xml2::xml_text(
          xml2::xml_find_first(a, ".//AuthorList/Author[1]/AffiliationInfo/Affiliation")),
        pub_type    = paste(xml2::xml_text(
          xml2::xml_find_all(a, ".//PublicationType")), collapse = "; "),
        mesh        = paste(xml2::xml_text(
          xml2::xml_find_all(a, ".//MeshHeading/DescriptorName")), collapse = "; ")
      )
    })
  }

# function to fetch in batches and see any errors that may occur
# stays within api limits (WITH KEY, must sleep longer if no key)

  fetch_all <- function(pmids, batch_size = 200) { 
    batches <- split( # splits pmids into batches
      pmids, ceiling(seq_along(pmids) / batch_size))
    map_dfr(seq_along(batches), function(i) { 
      Sys.sleep(0.15) 
      tryCatch(parse_articles(batches[[i]]), # map pmids to parse_articles
               error = function(e) { message( # error message
                 "Batch ", i, " failed: ", e$message); NULL })
    })
  }

# monthly windows, 2015-2025 to get monthly data
  months <- seq(as.Date("2015-01-01"), as.Date("2025-12-01"), by = "month")
  windows <- tibble(
    start = format(months, "%Y/%m/%d"),
    end   = format(seq(months[2], by = "month",
                       length.out = length(months)) - 1, "%Y/%m/%d")
  )

# function to pull one year at a time using montly windows
  pull_year <- function(yr) {
    w  <- windows[format(months, "%Y") == as.character(yr), ] # monthly windows
    pm <- map2_dfr(w$start, w$end, get_pmids) |> # gather pmids for each month
      distinct(pmid, .keep_all = TRUE) # keep only individual pmids (no duplicates)
    art <- fetch_all(pm$pmid) |> # fetch articles
      left_join(pm, by = "pmid") |> # add pmid data to get publication date
      mutate(pub_date = as.Date(window, format = "%Y/%m/%d"))
    message(yr, ": ", nrow(pm), " pmids, ", nrow(art), " articles") # message
    
    saveRDS(art, paste0(
      "Replication/Yearly_Articles/articles_", yr, ".rds")) # create 1 RDS object/year
    art
  }

# pull all years in a loop
# output is 10 RDS objects, one per year
  for (yr in 2015:2025) pull_year(yr)

# bind years
  articles <- map_dfr(2015:2025, ~ readRDS(
    paste0("Replication/Yearly_Articles/articles_", .x, ".rds")))|>
    distinct(pmid, .keep_all = TRUE)

# save as r object to recall
# saveRDS(articles, "Replication/articles_all_raw.rds")

# data cleaning-----------------------------------------------------------------
  articles_all_raw <- readRDS("Replication/articles_all_raw.rds")
#_______________________________________________________________________________

# keep journal articles only

table(unlist(strsplit(articles_all_raw$pub_type, "; "))) # possible pub_types
  # types to remove
  drop_types <- "Editorial|Comment|Letter|News|Published Erratum|Retracted Publication|Interview|Biography|Autobiography|Portrait|Lecture|Legal Case|Personal Narrative|Historical Article|Conference Proceedings|Introductory Journal Article|Duplicate Publication|Preprint|Dataset|Video-Audio Media|Clinical Trial Protocol|Clinical Trial, Veterinary|Observational Study,Veterinary|Randomized Controlled Trial, Veterinary"

articles <- articles_all_raw |> # drop unwanted types
  filter(!grepl(drop_types, pub_type)) 

# keep only first author US
  # pattern to find US affiliation for first author
  us_pattern <- "\\bUSA\\b|United States|U\\.S\\.A|, [A-Z]{2} [0-9]{5}"

articles <- articles |> # filter out research from other countries
  filter(!is.na(first_affil), grepl(us_pattern, first_affil))

# build variables for stm
articles <- articles |>
  mutate(
    text = paste(title, abstract), # title and abstract to tokenize
    pub_year = as.integer(format(pub_date, "%Y")),
    month_num = (as.integer(format(pub_date, "%Y")) - 2015) * 12 +
      as.integer(format(pub_date, "%m")),
    post_dobbs = as.integer(pub_date >= as.Date("2022-06-01")))

# saveRDS(articles, "Replication/articles_clean.rds") # saved for following sections

## manual check----

# to make sure US research is not filtered out

   # records that passed the pub-type filter (before the US filter)
    articles_pre_us_filter <- articles_all_raw |>
      filter(!grepl(drop_types, pub_type))
    # articles rejected by filter
    us_rejected <- articles_pre_us_filter |>
      filter(is.na(first_affil) | !grepl(us_pattern, first_affil))

    set.seed(1) # for replication
    View(us_rejected |> # check 50 random articles
         filter(!is.na(first_affil)) |>
         slice_sample(n = 50) |>
         select(pmid, first_affil))
    # 1 (2%) was US-based, so the filter excludes a small share of US research
    # Mostly affiliations that give a city but no state or country

    nrow(us_rejected)                      # size of the rejected group
    sum(is.na(us_rejected$first_affil))    # how many had no affiliation at all
#_______________________________________________________________________________
    
# prep for stm------------------------------------------------------------------
  articles <- readRDS("Replication/articles_clean.rds")
#_______________________________________________________________________________
  
  # create corpus
  corpus <- corpus(articles, docid_field = "pmid", text_field = "text")
  
  # tokenize
  toks <- tokens(corpus, remove_punct = TRUE, 
                 remove_numbers = TRUE, remove_symbols = TRUE)
  
  # clean tokens (lemmatize, remove stopwords)
  
  toks_clean <- toks |>
    tokens_tolower() |>
    tokens_remove(stopwords("en", source = "snowball"))
  
  types <- types(toks_clean) # unique words for speed in processing
  toks_clean <- tokens_replace( # lemmatize
    toks_clean, types, lemmatize_words(types), valuetype = "fixed")
      
  custom_stopwords <- # ***added post dfm transformation
    c("women", "woman", "female", "study", "patient", "result", "conclusion",
      "objective", "background", "method", "methods", "results", "conclusions",
      "associate", "include", "use", "p", "ci", "copyright", "datum", "outcome",
      "increase", "high", "low", "among", "may", "compare", "effect", "group", 
      "analysis", "find", "model", "factor", "year", "report", "identify", 
      "rate", "level", "week", "time", "assess", "test", "change", "early", 
      "association", "associate", "cohort", "can", "also", "however", "good",
      "little", "need", "examine", "significant", "significantly",
      "participant", "impact", "provide", "suggest", "research", "difference",
      "measure", "experience", "case", "reduce", "development")
  
  toks_clean <- toks_clean |>
    tokens_remove(custom_stopwords)|> # remove custom stopwords
    tokens_select(pattern = "^.{3,}$", # drop under 3 letters
                  valuetype = "regex") 
  
  # build DTM
      d0 <- dfm(toks_clean)
      dfm_all <- dfm_trim(d0, min_docfreq = 20,
                          max_docfreq = 0.5 * ndoc(d0),
                          docfreq_type = "count")
      
      # check top tokens (***used to create more custom stopwords)
      topfeatures(dfm_all, 50)
     
      # format for stm
      stm_in  <- convert(dfm_all, to = "stm")
      
# saveRDS(stm_in, "Replication/stm_input.rds") # saved for following sections
  
#_______________________________________________________________________________
# choose k ---------------------------------------------------------------------
  stm_in <- readRDS("Replication/stm_input.rds")
#_______________________________________________________________________________     
  set.seed(123) # for replication
      
    # test 10, 15, 20, 25, 30, and 40
    # takes 30+ minutes to run
    k_search <- searchK(stm_in$documents, stm_in$vocab,
                               K = c(10, 15, 20, 25, 30, 40),
                               prevalence = ~ post_dobbs + s(month_num),
                               data = stm_in$meta, init.type = "Spectral")
    
# saveRDS(k_search, "Replication/k_search.rds") # saved for replication
      
# Results + plot
    k_search <- readRDS("k_search.rds")
    plot(k_search) # k = 30 looks best
    
#_______________________________________________________________________________
# run model --------------------------------------------------------------------
  stm_in <- readRDS("Replication/stm_input.rds")
#_______________________________________________________________________________
  set.seed(123) # for replication     

  # model, K = 30
    fit30 <- stm(stm_in$documents, stm_in$vocab, K = 30,
                 prevalence = ~ post_dobbs + s(month_num), data = stm_in$meta,
                 init.type = "Spectral", max.em.its = 75, verbose = TRUE)
    
# saveRDS(fit30, "Replication/fit30.rds") # saved for following sections
      
#_______________________________________________________________________________     
# analysis ---------------------------------------------------------------------
  # Read in these three objects for following analysis sections
  articles <- readRDS("Replication/articles_clean.rds")
  stm_in <- readRDS("Replication/stm_input.rds")
  fit30 <- readRDS("Replication/fit30.rds")
#_______________________________________________________________________________ 
  ## articles per month----
  monthly_n <- articles |> count(month_num) |>
    mutate(year = 2015 + (month_num - 1) / 12)
  summary(monthly_n$n)
  
  ggplot(monthly_n, aes(year, n)) +
    geom_col(fill = "#562900") +
    geom_vline(xintercept = 2015 + 89 / 12, 
               linetype = "dashed", color = "grey40") +
    labs(x = NULL, y = "Articles per month", 
         title = "Monthly article volume") +
    theme_minimal(base_size = 14) +
    theme(text = element_text(family = "serif"), 
          plot.title = element_text(hjust = .5),
          plot.title.position = "plot", panel.grid.minor = element_blank())
  
  ## label topics----
    labelTopics(fit30, n = 8)
      
# key topics:
  # Topic 6 : abortion (abortion, law, legal, dobbs, mifepristone, post-roe)
  # Topic 17: contraception (contraceptive, larc, iud, unintended, counsel)
  # Topic 9 : infertility and pregnancy loss (ivf, infertility, miscarriage)
  # Topic 12: sexual & reproductive experiences (reproductive, sexual, norm)
  # Topic 29: racial birth disparities (black, racial, preterm, lbw)

# possible control topics:
  # Topic 19: breast cancer/menopause (hormone, cancer, menopausal, breast)
  # Topic 30: bone health/postmenopausal (density, fracture, osteoporosis)
  # Topic 7/10: hypertensive disorders/cardiovascular disease 
  # Topics 3, 13, 20, 28: other
    # 3: alcohol, 13: environmental exposures, 20: diet, 28: genetics)
      
      # validation
      # three highest-probability abstracts for each key topic
      texts <- articles$abstract[match(names(stm_in$documents), articles$pmid)]
      thoughts <- findThoughts(fit30, texts = texts, n = 3,
                               topics = c(6, 17, 9, 12, 29, 19, 30, 7))
      thoughts
      
      # Topic 6 (abortion) and Topic 17 contraception) matched their labels
        # some abstracts studied non-US populations
      # Topic 19 mixes menopause, breast cancer, and hormone physiology

     # Highest Prob: health, sexual, reproductive, women's, social, care, adolescent, interview 
 #	 FREX: srh, violence, ipv, gender, theme, qualitative, cultural, norm 
 	 #Lift: oppression, orgasm, romantic, srh, bisexual, gay, phenomenological, srhr 
 	# Score: sexual, srh, health, women's, social, reproductive, ipv, violence 
 
  ## plot difference in coefficients ----
      
    # estimated effect of dobbs
      eff <- estimateEffect(1:30 ~ post_dobbs + s(month_num), fit30,
                            meta = stm_in$meta, uncertainty = "Global")
      
      # saveRDS(eff, "Replication/eff.rds") # for following sections
      
    # label topics
      topic_key <- tribble(
        ~topic, ~label,                                  ~group,
        6,      "Abortion",                              "Reproductive",
        17,     "Contraception",                         "Reproductive",
        9,      "Infertility/\nPregnancy Loss",          "Reproductive",
        12,     "Sexual & Reproductive\nExperiences",    "Reproductive",
        30,     "Postmenopause",                         "Control",
        7,      "Hypertension/\nCardiovascular Disease", "Control"
      )
      # for following sections
      # saveRDS(topic_key, "Replication/topic_key.rds")
      
      # create object with topics, means, and cis
      p <- plot.estimateEffect(
        eff, covariate = "post_dobbs", topics = topic_key$topic, model = fit30,
        method = "difference", cov.value1 = 1, cov.value2 = 0, omit.plot = TRUE)
      
      # transform into a tibble for ggplot
      diff_df <- tibble(
        topic = p$topics, estimate = unlist(p$means),
        ci.lower = map_dbl(p$cis, 1), ci.upper = map_dbl(p$cis, 2)) |>
        left_join(topic_key, by = "topic") |>
        mutate(label = fct_reorder(label, estimate),
               sig = ci.lower > 0 | ci.upper < 0)
      
      # plot expected difference in topic proportion
      coef_plot <- ggplot(
        diff_df, aes(x = estimate, y = label, color = group)) +
        geom_vline(
          xintercept = 0, linetype = "dashed", color = "grey40") +
        geom_pointrange(
          aes(xmin = ci.lower, xmax = ci.upper), linewidth = 0.7) +
        scale_color_manual(
          values = c("Reproductive" = "#562900",
                     "Control" = "#8DB0C2")) +
        labs(
          x = "Change in expected proportion",
          y = NULL,
          title = "Post-Dobbs change in topic prevalence",
          subtitle = "Adjusted for a smooth time trend") +
        theme_minimal(
          base_size = 14) +
        theme(
          text = element_text(family = "serif"),
          plot.title = element_text(hjust = .5),
          plot.subtitle = element_text(hjust = .5),
          plot.title.position = "plot",
          legend.title = element_blank(),
          panel.grid.minor = element_blank())
      coef_plot
 
 # export plot
 # ggsave("Figures/coef_plot.png", coef_plot, width = 8, height = 5, dpi = 300)
 
      # get coefficients
      diff_df |> mutate(label = gsub("\n", " ", label)) |>
        select(label, estimate, ci.lower, ci.upper)
  
  ## plot monthly topic share ----
 
        eff <- readRDS("Replication/eff.RDS")
        topic_key <- readRDS("Replication/topic_key.RDS")
      
        #create object with means and cis by month
         p2 <- plot.estimateEffect(
           eff, covariate = "month_num", topics = topic_key$topic, 
           model = fit30, method = "continuous", omit.plot = TRUE)
 
        # transform into a tibble for ggplot
        time_df <- map_dfr(seq_along(p2$topics), function(i) {
            tibble(
              topic = p2$topics[i], month = p2$x, estimate = p2$means[[i]],
              ci.lower = p2$ci[[i]][1, ], ci.upper = p2$ci[[i]][2, ])}) |>
          left_join(topic_key, by = "topic") |>
          mutate(year = 2015 + (month - 1) / 12)|>
          mutate(label = factor(label, levels = c(
            "Abortion", "Contraception", "Infertility/\nPregnancy Loss",
            "Sexual & Reproductive\nExperiences",
            "Hypertension/\nCardiovascular Disease", "Postmenopause")))
        
        # plot monthly topic share
        time_plot <- ggplot(
          time_df, aes(x = year, y = estimate, color = group, fill = group)) +
          geom_ribbon(
            aes(ymin = ci.lower, ymax = ci.upper), alpha = 0.2, color = NA) +
          geom_line(linewidth = 0.9) +
          geom_vline(
            xintercept = 2015 + 89 / 12, linetype = "dashed", color = "grey40") +
          facet_wrap(~ label, nrow = 2, dir = "v", scales = "free_y") +
          scale_color_manual(
            values = c("Reproductive" = "#562900", "Control" = "#8DB0C2")) +
          scale_fill_manual(
            values = c("Reproductive" = "#562900", "Control" = "#8DB0C2")) +
          scale_x_continuous(breaks = seq(2015, 2025, 2)) +
          labs(
            x = NULL,
            y = "Expected topic proportion",
            title = "Topic prevalence over time",
            subtitle = "Dashed line = June 2022") +
          theme_minimal(
            base_size = 14) +
          theme(
            text = element_text(family = "serif"),
            plot.title = element_text(hjust = .5),
            plot.subtitle = element_text(hjust = .5),
            plot.title.position = "plot",
            legend.position = "none",
            strip.text = element_text(face = "bold"),
            panel.grid.minor = element_blank())
        time_plot
        
# export plot
# ggsave("Figures/time_plot.png", time_plot, width = 10, height = 6, dpi = 300)

  ## plot keyword time series ----

      # locate keywords per article
      kw <- articles |>
        mutate(txt = tolower(paste(title, abstract)),
       abortion      = grepl("\\babortion", txt), 
       # exclude miscarriage use
       abortion_ind  = abortion & !grepl("spontaneous abortion|missed abortion|threatened abortion|recurrent abortion|septic abortion", txt),
       dobbs         = grepl("\\bdobbs\\b|\\broe v\\.? wade|post-roe", txt),
       contraception = grepl("contracepti", txt),   # comparison
       menopause     = grepl("menopaus", txt))      # control
        
      # saveRDS(kw, "Replication/kw.rds") # for replication
        
      # label keywords
      kw_key <- tibble::tribble(
        ~keyword,        ~label,                      ~group,
        "abortion_ind",  "Abortion",                  "Reproductive",
        "contraception", "Contraception",             "Reproductive",
        "dobbs",         "Dobbs / Roe mentions",      "Reproductive",
        "menopause",     "Menopause",                 "Control")
      
      # group mentions by month
      kw_monthly <- kw |>
        group_by(month_num) |>
        summarise(across(c(abortion_ind, contraception, dobbs, menopause),
                         mean), .groups = "drop") |>
        pivot_longer(-month_num, names_to = "keyword", values_to = "share") |>
        left_join(kw_key, by = "keyword") |>
        mutate(year  = 2015 + (month_num - 1) / 12,
               label = factor(label, levels = c("Abortion", "Contraception",
                                          "Dobbs / Roe mentions", "Menopause")))
        # plot article mentions per month
        keyword_plot <- ggplot(
          kw_monthly, aes(x = year, y = share, color = group)) +
          geom_line(
            alpha = 0.3, linewidth = 0.4) +
          geom_smooth(
            method = "loess", span = 0.4, se = FALSE, linewidth = 0.9) +
          geom_vline(
            xintercept = 2015 + 89 / 12, 
            linetype = "dashed", color = "grey40") +
          facet_wrap( 
            ~ label, nrow = 2, dir = "v", scales = "free_y") +
          scale_color_manual(
            values = c("Reproductive" = "#562900",
               "Control" = "#8DB0C2")) +
          scale_x_continuous(
            breaks = seq(2015, 2025, 2)) +
          scale_y_continuous(
            labels = scales::percent_format(accuracy = 1)) +
          labs(
            x = NULL,
            y = "Share of articles mentioning keyword",
            title = "Keyword mentions over time",
            subtitle = "Dashed line = June 2022") +
          theme_minimal(
            base_size = 14) +
          theme(
            text = element_text(family = "serif"),
            plot.title = element_text(hjust = .5),
            plot.subtitle = element_text(hjust = .5),
            plot.title.position = "plot",
            legend.position = "none",
            strip.text = element_text(face = "bold"),
            panel.grid.minor = element_blank())
        keyword_plot

# export plot
# ggsave("Figures/keyword_plot.png", keyword_plot, width = 10, height = 6, dpi = 300)

  ## segmented regression ----

  kw <- readRDS("Replication/kw.rds")
        
  # monthly kewywords for regression
  monthly_kw <- kw |>
    group_by(month_num) |>
    summarise(n = n(), abortion = sum(abortion_ind),
              contraception = sum(contraception), 
              menopause = sum(menopause),
              .groups = "drop") |>
    mutate(post_dobbs = as.integer(month_num >= 90),
           post_time  = pmax(0, month_num - 90))
  
  # function that runs quasibinomial regression and output is tibble
  fit_kw <- function(v) {
    m <- glm(cbind(monthly_kw[[v]], monthly_kw$n - monthly_kw[[v]]) ~
               month_num + post_dobbs + post_time,
             data = monthly_kw, family = quasibinomial)
    as_tibble(exp(cbind(OR = coef(m), confint.default(m))), rownames = "term")|>
      mutate(keyword = v, dispersion = summary(m)$dispersion)
  }
  
  # map monthly keywords to function
  kw_results <- map_dfr(c("abortion", "contraception", "menopause"), fit_kw) |>
    filter(term != "(Intercept)") |>
    mutate(across(c(OR, `2.5 %`, `97.5 %`, dispersion), ~ round(.x, 3)))
  
  kw_results
  
  # saveRDS(kw_results, "Replication/kw_results.RDS") # for replication
  
  ## plot top words----

      topic_key <- readRDS("Replication/topic_key.rds")
  
      # reorder topics
      topic_key <- topic_key |>
         mutate(
           label = factor(label, levels = c(
            "Abortion", "Contraception", "Infertility/\nPregnancy Loss",
            "Sexual & Reproductive\nExperiences",
            "Hypertension/\nCardiovascular Disease", "Postmenopause")),
            group = factor(group, levels = c(
              "Reproductive", "Control")))  
      
      # get beta (probability) values, select top 10 for each topic
      beta_df <- tidy(fit30, matrix = "beta") |>
        filter(topic %in% topic_key$topic) |>
        group_by(topic) |>
        slice_max(beta, n = 10, with_ties = FALSE) |>
        ungroup() |>
        left_join(topic_key, by = "topic") |>
        mutate(term = reorder_within(term, beta, label))
      
      # plot top words
      top_words_plot <- ggplot(beta_df, aes(x = beta, y = term, fill = group)) +
        geom_col() +
        scale_y_reordered() +
        facet_wrap(~ label, nrow = 2, dir = "v", scales = "free_y") +
        scale_fill_manual(
          values = c("Reproductive" = "#562900","Control" = "#8DB0C2"),
          labels = c("Reproductive" = "Reproductive health topics",
                     "Control" = "Control topics"))+
        labs(x = "Word probability (beta)", y = NULL,
             title = "Top words by topic, labeled") +
        theme_minimal(base_size = 14) +
        theme(text = element_text(family = "serif"),
              plot.title = element_text(hjust = .5),
              plot.title.position = "plot",
              legend.position = "top",
              legend.location = "plot",
              legend.title = element_blank(),
              strip.text = element_text(face = "bold"),
              panel.grid.minor = element_blank())
        top_words_plot

#  export plot
# ggsave("Figures/top_words_plot.png", top_words_plot, width = 10, height = 6, dpi = 300)

#_______________________________________________________________________________