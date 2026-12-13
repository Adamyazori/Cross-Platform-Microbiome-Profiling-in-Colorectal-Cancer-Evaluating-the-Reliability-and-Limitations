/*=====================================================================
  CRC microbiome prediction: WGS and RNA-seq  (corrected version)

  Changes from the original script are marked  ** CHANGED **  and are
  summarised in the accompanying notes. The analysis follows the
  Methods section "Predictive modeling of tumor status versus normal
  status":
    WGS     : top-5% taxa -> univariable logistic screening (P < 0.05)
              -> multivariable logistic regression
              (primary model WITH FF, sensitivity model WITHOUT FF)
    RNA-seq : top-5% taxa -> stepwise logistic regression
              (SLENTRY = SLSTAY = 0.20)
    Both    : stratified 4-fold CV x 10 repetitions, fixed seeds;
              per-repetition AUC and Youden-index cutoff;
              mean +/- SD across the 10 repetitions.
=====================================================================*/

%let path = /home/u64668277;   /* folder that holds the six CSV files */
%let seed = 20260810;             /* ** CHANGED ** one base seed for all CV */

/*=====================================================================
  GENERAL MACROS  (** CHANGED **: one shared implementation for WGS and
  RNA-seq so that both platforms are validated identically)
=====================================================================*/

/*---------------------------------------------------------------------
  %RepeatedCV
    Stratified 4-fold cross-validation repeated &reps times.
    data  = analysis dataset (one row per sample)
    y     = binary outcome (1 = Tumor, 0 = Normal)
    vars  = predictor list (fixed model)
    out   = dataset of out-of-fold predicted probabilities
---------------------------------------------------------------------*/
%macro RepeatedCV(data=, y=Tumor, vars=, out=, reps=10, k=4);

    proc sort data=&data out=_cv_base;
        by &y;
    run;

    data &out;
        length Run $32 Rep Fold &y Pred_Prob 8;
        stop;
    run;

    %do rep = 1 %to &reps;

        /* Stratified random split into k folds, reproducible seed */
        proc surveyselect data=_cv_base out=_cv_split
                          groups=&k seed=%eval(&seed + &rep) noprint;
            strata &y;
        run;

        %do fold = 1 %to &k;

            data _train _test;
                set _cv_split;
                if GroupID = &fold then output _test;
                else output _train;
            run;

            /* Fit on training folds only */
            proc logistic data=_train outmodel=_cv_model noprint;
                model &y(event='1') = &vars;
            run;

            /* Score the held-out fold */
            proc logistic inmodel=_cv_model noprint;
                score data=_test out=_test_scored;
            run;

            data _test_scored;
                length Run $32;
                set _test_scored;
                Rep       = &rep;
                Fold      = &fold;
                Pred_Prob = P_1;
                keep Run Rep Fold &y Pred_Prob;
            run;

            proc append base=&out data=_test_scored force;
            run;

        %end;
    %end;

%mend RepeatedCV;

/*---------------------------------------------------------------------
  %CVSummary
    For each repetition: AUC (c statistic) of the out-of-fold
    predictions, the Youden-optimal cutoff, and accuracy, sensitivity,
    specificity, PPV and NPV at that cutoff. Then mean +/- SD across
    repetitions.
---------------------------------------------------------------------*/
%macro CVSummary(pred=, y=Tumor, label=);

    proc sort data=&pred;
        by Rep;
    run;

    /* AUC per repetition */
    ods exclude all;
    ods output Association=_auc_raw;
    proc logistic data=&pred;
        by Rep;
        model &y(event='1') = Pred_Prob;
    run;
    ods exclude none;

    data _auc;
        set _auc_raw;
        if Label2 = "c";
        AUC = nValue2;
        keep Rep AUC;
    run;

    /* Evaluate every observed probability as a cutoff, within repetition */
    proc sql;
        create table _cut as
        select a.Rep,
               a.Pred_Prob as Cutoff,
               sum(b.&y=1 and b.Pred_Prob >= a.Pred_Prob) as TP,
               sum(b.&y=0 and b.Pred_Prob <  a.Pred_Prob) as TN,
               sum(b.&y=0 and b.Pred_Prob >= a.Pred_Prob) as FP,
               sum(b.&y=1 and b.Pred_Prob <  a.Pred_Prob) as FN
        from (select distinct Rep, Pred_Prob from &pred) as a
             inner join &pred as b
             on a.Rep = b.Rep
        group by a.Rep, a.Pred_Prob;
    quit;

    data _cut;
        set _cut;
        Sensitivity = TP / (TP + FN);
        Specificity = TN / (TN + FP);
        Youden      = Sensitivity + Specificity - 1;
        Accuracy    = (TP + TN) / (TP + TN + FP + FN);
        if (TP + FP) > 0 then PPV = TP / (TP + FP);
        if (TN + FN) > 0 then NPV = TN / (TN + FN);
    run;

    proc sort data=_cut;
        by Rep descending Youden descending Accuracy;
    run;

    data _opt;
        set _cut;
        by Rep;
        if first.Rep;
    run;

    data &label._CV_Final;
        merge _opt _auc;
        by Rep;
    run;

    title "&label - Performance by Cross-Validation Repetition";
    proc print data=&label._CV_Final noobs;
        var Rep AUC Cutoff Sensitivity Specificity Accuracy PPV NPV Youden;
        format AUC Cutoff Youden 8.4
               Sensitivity Specificity Accuracy PPV NPV percent8.2;
    run;

    title "&label - Repeated 4-Fold CV Summary (mean +/- SD of 10 repetitions)";
    proc means data=&label._CV_Final n mean std min max maxdec=4;
        var AUC Cutoff Sensitivity Specificity Accuracy PPV NPV Youden;
    run;
    title;

%mend CVSummary;

/*---------------------------------------------------------------------
  %ApparentAUC
    Full-data (apparent) AUC with 95% CI for a fitted model.
    ** CHANGED **: the original used ROCCONTRAST without any ROC
    statement, which does not produce the CI. This fits the model,
    then uses NOFIT + ROC PRED= to obtain the ROC association table.
---------------------------------------------------------------------*/
%macro ApparentAUC(data=, y=Tumor, vars=, label=);

    proc logistic data=&data noprint;
        model &y(event='1') = &vars;
        output out=_app_pred pred=_p;
    run;

    title "&label - Apparent (full-data) AUC with 95% CI";
    ods output ROCAssociation=&label._AppAUC;
    proc logistic data=_app_pred;
        model &y(event='1') = / nofit;
        roc "&label" pred=_p;
    run;
    title;

%mend ApparentAUC;


/*=====================================================================
  PART 1. WGS
=====================================================================*/

/* 1.1 Import -------------------------------------------------------*/
proc import datafile="&path./metadata_from_wgs_complete_ps.csv"
            out=wgs_metadata dbms=csv replace;
    guessingrows=max;
run;

proc import datafile="&path./otu_relative_abundance_from_wgs_complete_ps.csv"
            out=wgs_abundance dbms=csv replace;
    guessingrows=max;
run;

proc import datafile="&path./tax_table_from_wgs_complete_ps.csv"
            out=wgs_tax dbms=csv replace;
    guessingrows=max;
run;

/* ** CHANGED **: taxon ID (VAR1) converted to text in every table, so the
   joins work whether a CSV stored the IDs quoted ("158") or unquoted (158) */
%macro CharID(ds);
    data &ds;
        set &ds(rename=(VAR1=_id_in));
        length VAR1 $40;
        VAR1 = strip(vvaluex('_id_in'));
        drop _id_in;
    run;
%mend CharID;
%CharID(wgs_abundance);
%CharID(wgs_tax);

/* 1.2 Analytic sample = metadata rows that have an abundance column --*/
proc contents data=wgs_abundance out=_wgs_vars(keep=name) noprint;
run;

proc sql;
    create table wgs_meta_matched as
    select a.*
    from wgs_metadata as a
         inner join _wgs_vars as b
         on upcase(strip(a.Run)) = upcase(strip(b.name));
quit;

data wgs_meta_matched;
    set wgs_meta_matched;
    if      Condition = "Tumor"  then Tumor = 1;
    else if Condition = "Normal" then Tumor = 0;
run;

title "WGS analytic sample (expected N = 923: 167 FF, 76 FFPE, 644 stool, 36 mucosa)";
proc freq data=wgs_meta_matched;
    tables Condition 'Tissue.Type'n 'Tissue.Type'n*Condition / missing;
run;
title;

/*---------------------------------------------------------------------
  %BuildTopTaxa
    Ranks features by mean relative abundance across the samples of
    the given analytic set only, keeps the top &ntop, and returns a
    sample-level dataset with predictors <prefix>1-<prefix>&ntop on
    the percentage scale.
    ** CHANGED **: the original "WITH FF" ranking averaged over every
    numeric column of the abundance file rather than over the 887
    analytic samples, and percentage conversion was repeated in
    several duplicated steps.
---------------------------------------------------------------------*/
%macro BuildTopTaxa(meta=, abund=, tax=, ntop=, prefix=, out=);

    proc sql noprint;
        select nliteral(strip(Run)) into :_samples separated by ' '
        from &meta;
    quit;

    data _mean;
        set &abund(keep=VAR1 &_samples);
        Mean_Abundance = mean(of &_samples);
        keep VAR1 Mean_Abundance;
    run;

    proc sql;
        create table _ranked as
        select a.VAR1, a.Mean_Abundance, b.Genus, b.Species
        from _mean as a left join &tax as b
             on a.VAR1 = b.VAR1
        order by a.Mean_Abundance desc;
    quit;

    data &out._lookup;
        set _ranked(obs=&ntop);
        length Feature $8;
        Rank    = _N_;
        Feature = cats("&prefix", Rank);
    run;

    title "&out - Top &ntop taxa by mean relative abundance";
    proc print data=&out._lookup noobs;
        var Rank Feature VAR1 Mean_Abundance Genus Species;
        format Mean_Abundance 10.6;
    run;
    title;

    proc sql;
        create table _top as
        select b.Feature, a.*
        from &abund(keep=VAR1 &_samples) as a
             inner join &out._lookup as b
             on a.VAR1 = b.VAR1
        order by b.Rank;
    quit;

    proc transpose data=_top(drop=VAR1) out=_wide(rename=(_NAME_=Run) drop=_LABEL_);
        id Feature;
        var _numeric_;
    run;

    proc sort data=_wide;  by Run; run;
    proc sort data=&meta out=_meta; by Run; run;

    data &out;
        merge _meta(in=a) _wide(in=b);
        by Run;
        if a and b;
        array f{&ntop} &prefix.1-&prefix.&ntop;
        do _i = 1 to &ntop;
            f{_i} = f{_i} * 100;   /* proportion -> percentage points */
        end;
        drop _i;
    run;

%mend BuildTopTaxa;

/* 1.3 WITH FF dataset (N = 923), top 20 taxa M1-M20 -----------------*/
%BuildTopTaxa(meta=wgs_meta_matched, abund=wgs_abundance, tax=wgs_tax,
              ntop=20, prefix=M, out=wgs_withFF);

/* 1.4 WITHOUT FF dataset (N = 756), top 20 taxa N1-N20 --------------*/
data wgs_meta_noFF;
    set wgs_meta_matched;
    if 'Tissue.Type'n ne "FF";
run;

%BuildTopTaxa(meta=wgs_meta_noFF, abund=wgs_abundance, tax=wgs_tax,
              ntop=20, prefix=N, out=wgs_noFF);

/*---------------------------------------------------------------------
  %UniScreen
    Univariable logistic regression for each candidate taxon;
    returns OR per 1 percentage point, Wald 95% CI and P value, and
    puts the taxa with P < &alpha into macro variable &selvar.
    ** CHANGED **: the selected taxa are now taken from the output
    rather than typed by hand, so the multivariable model is always
    consistent with the screening table.
---------------------------------------------------------------------*/
%macro UniScreen(data=, prefix=, n=, alpha=0.05, out=, selvar=);

    %global &selvar;

    data &out;
        length Feature $8 OR Lower95 Upper95 Pvalue 8;
        stop;
    run;

    %do i = 1 %to &n;
        ods exclude all;
        ods output ParameterEstimates=_pe;
        proc logistic data=&data;
            model Tumor(event='1') = &prefix&i;
        run;
        ods exclude none;

        data _pe;
            length Feature $8;
            set _pe;
            if upcase(Variable) = upcase("&prefix&i");
            Feature = "&prefix&i";
            OR      = exp(Estimate);
            Lower95 = exp(Estimate - 1.96*StdErr);
            Upper95 = exp(Estimate + 1.96*StdErr);
            Pvalue  = ProbChiSq;
            keep Feature OR Lower95 Upper95 Pvalue;
        run;

        proc append base=&out data=_pe force;
        run;
    %end;

    proc sql noprint;
        select Feature into :&selvar separated by ' '
        from &out
        where Pvalue < &alpha;
    quit;

    title "&out - Univariable logistic regression (OR per 1 percentage point)";
    proc print data=&out noobs;
        format OR Lower95 Upper95 8.3 Pvalue pvalue6.4;
    run;
    title;

    %put NOTE: Taxa selected for the multivariable model (P < &alpha): &&&selvar;

%mend UniScreen;

/* 1.5 Univariable screening ----------------------------------------*/
%UniScreen(data=wgs_withFF, prefix=M, n=20, out=wgs_withFF_uni, selvar=wgs_sel_withFF);
/* Earlier analysis (N = 887, mucosa missing) selected M3 M4 M6 M7 M8 M9 M11 M15 M19 */

%UniScreen(data=wgs_noFF, prefix=N, n=20, out=wgs_noFF_uni, selvar=wgs_sel_noFF);
/* Earlier analysis (N = 720, mucosa missing) selected N2 N5 N6 N7 N8 N11 N15 */

/* 1.6 Multivariable models (full data) ------------------------------*/
title "WGS WITH FF - Multivariable logistic regression";
proc logistic data=wgs_withFF;
    model Tumor(event='1') = &wgs_sel_withFF / clodds=wald;
run;

title "WGS WITHOUT FF - Multivariable logistic regression (sensitivity model)";
proc logistic data=wgs_noFF;
    model Tumor(event='1') = &wgs_sel_noFF / clodds=wald;
run;
title;

%ApparentAUC(data=wgs_withFF, vars=&wgs_sel_withFF, label=WGS_withFF);
%ApparentAUC(data=wgs_noFF,   vars=&wgs_sel_noFF,   label=WGS_noFF);

/* 1.7 Repeated cross-validation --------------------------------------
   ** CHANGED **
   - fixed, reproducible seeds (the original used RAND without
     CALL STREAMINIT, so folds changed on every run)
   - Youden cutoff and accuracy/sensitivity/specificity/PPV/NPV are now
     computed from the cross-validated predictions in each repetition
     (the original computed them from the full-data fitted
     probabilities, which does not match the Methods)
-------------------------------------------------------------------*/
%RepeatedCV(data=wgs_withFF, vars=&wgs_sel_withFF, out=WGS_withFF_CVPred);
%CVSummary(pred=WGS_withFF_CVPred, label=WGS_withFF);

%RepeatedCV(data=wgs_noFF, vars=&wgs_sel_noFF, out=WGS_noFF_CVPred);
%CVSummary(pred=WGS_noFF_CVPred, label=WGS_noFF);


/*=====================================================================
  PART 2. RNA-seq
=====================================================================*/

/* 2.1 Import -------------------------------------------------------*/
proc import datafile="&path./metadata_from_rna_complete_ps.csv"
            out=rna_metadata dbms=csv replace;
    guessingrows=max;
run;

proc import datafile="&path./otu_relative_abundance_from_rna_complete_ps.csv"
            out=rna_abundance dbms=csv replace;
    guessingrows=max;
run;

proc import datafile="&path./tax_table_from_rna_complete_ps.csv"
            out=rna_taxonomy dbms=csv replace;
    guessingrows=max;
run;

/* ** CHANGED **: taxon ID (VAR1) as text in both tables (see %CharID) */
%CharID(rna_abundance);
%CharID(rna_taxonomy);

/* 2.2 Analytic sample ----------------------------------------------*/
proc contents data=rna_abundance out=_rna_vars(keep=name) noprint;
run;

proc sql;
    create table rna_meta_matched as
    select a.*
    from rna_metadata as a
         inner join _rna_vars as b
         on upcase(strip(a.Run)) = upcase(strip(b.name));
quit;

data rna_meta_matched;
    set rna_meta_matched;
    if      strip(upcase(Condition)) = "TUMOR"  then Tumor = 1;
    else if strip(upcase(Condition)) = "NORMAL" then Tumor = 0;
run;

title "RNA-seq analytic sample (expected N = 468)";
proc freq data=rna_meta_matched;
    tables Condition Tumor 'Tissue.Type'n / missing;
run;
title;

/* 2.3 Top 5% taxa (species-annotated taxa only, rounded up) ---------
   Kept as in the original: ranking restricted to taxa with a species
   assignment; number kept = CEIL(0.05 x number of eligible taxa) = 38.
-------------------------------------------------------------------*/
data _rna_tax_sp;
    set rna_taxonomy;
    if not missing(Species);
run;

proc sql noprint;
    select count(*) into :N_rna_taxa trimmed
    from _rna_tax_sp as t
         inner join rna_abundance(keep=VAR1) as a
         on t.VAR1 = a.VAR1;
quit;

%let N_rna_top = %sysfunc(ceil(%sysevalf(&N_rna_taxa * 0.05)));
%put NOTE: Eligible RNA taxa = &N_rna_taxa / Top 5 percent = &N_rna_top (expected 38);

/* Restrict the abundance matrix to species-annotated taxa */
proc sort data=rna_abundance;  by VAR1; run;
proc sort data=_rna_tax_sp;    by VAR1; run;
data rna_abundance_sp;
    merge rna_abundance(in=a) _rna_tax_sp(in=b keep=VAR1);
    by VAR1;
    if a and b;
run;

%BuildTopTaxa(meta=rna_meta_matched, abund=rna_abundance_sp, tax=rna_taxonomy,
              ntop=&N_rna_top, prefix=M, out=rna_top5);

/* 2.4 Stepwise selection --------------------------------------------
   ** CHANGED **: the original comment called this "AIC-based"; it is
   P-value-based stepwise selection (SLENTRY = SLSTAY = 0.20).
-------------------------------------------------------------------*/
ods output ParameterEstimates=RNA_Stepwise_PE;
title "RNA-seq - Stepwise logistic regression (SLENTRY = SLSTAY = 0.20)";
proc logistic data=rna_top5;
    model Tumor(event='1') = M1-M&N_rna_top
          / selection=stepwise slentry=0.20 slstay=0.20;   /* ** CHANGED **: no DETAILS, so ParameterEstimates holds the final model only */
run;
title;

/* ** CHANGED **: selected taxa read from the stepwise output */
proc sql noprint;
    select Variable into :rna_sel separated by ' '
    from RNA_Stepwise_PE
    where upcase(Variable) ne "INTERCEPT";
quit;
%put NOTE: RNA taxa selected by stepwise regression: &rna_sel;
/* Expected from the manuscript: M2 M3 M5 M11 M12 M13 M15 M18 M22 M24 M30 M34 M37 (13 taxa) */

/* 2.5 Final model (full data) --------------------------------------*/
title "RNA-seq - Final multivariable logistic regression";
proc logistic data=rna_top5;
    model Tumor(event='1') = &rna_sel / clodds=wald;
run;
title;

%ApparentAUC(data=rna_top5, vars=&rna_sel, label=RNA);

/* 2.6 Repeated cross-validation --------------------------------------
   ** CHANGED **: the 0.50-cutoff summary and the pooled (all
   repetitions combined) AUC and Youden cutoff were removed; the
   Methods report the mean +/- SD of per-repetition AUC and of
   performance at the per-repetition Youden cutoff, which %CVSummary
   computes.
-------------------------------------------------------------------*/
%RepeatedCV(data=rna_top5, vars=&rna_sel, out=RNA_CVPred);
%CVSummary(pred=RNA_CVPred, label=RNA);

/* End of program */
