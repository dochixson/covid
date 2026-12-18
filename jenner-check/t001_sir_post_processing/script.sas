/* Below are assumption and variable inputs */
		
		proc datasets lib=work kill;quit;		
			%let Admission_Rate=1.0; /*setting to 1 as our total population is reduced to 3% of total to mimic 3% admit rate*/
			%LET HOSP_LOS=7; /*Hospital Length of Stay*/
			%let DiagnosedRate=1.0; /* 1.0 is no adjustment for missed diagnosis*/
			%let ICUPercent =.25;
%let VentPercent=.22; /*Percent of admitted needing ICU*/
			%let KnownAdmits=5.0; /*Number of total admits at start of curve*/
/* population of 21 counties arround cuyahoga= 4390484 *.03*(.23+.29)	=68473		 */
/*N (Population)*/%let Population=68490;/*this is CC market share and UH market share* 3% admit *total population of 21 county */
			%let MarketSharePercent=1.0;/*Market share percent - this is no longer used so set to 1.0*/
			%let RecoveryDays=14; /* number of days remaining in Infectious column*/
			%let Scenario=base; %let ScenarioSource=BATCH;
%let doublingtime=4.25; /*Not used in fitting algorithm in favor of calculated R(0) and R(t)*/
			%let DAY_ZERO='13MAR2020'd;
			%let ECMO_RATE=.03; /*Percent of admissions that require ECMO*/
			%let ECMO_LOS=6; /*Length of stay for those using ECMO*/
			%LET VENT_RATE=.22; /*percent of admitted needing ventilation*/
			%LET VENT_LOS=10; /*Length of stay for those on invasive ventilator*/
			%LET DIAL_RATE=.03; /*percent of admissions needing dialysis*/
			%LET DIAL_LOS=11; /* length of stay for those utilizing dialysis*/
			%LET ICU_LOS=17; /*length of stay for those in ICU*/
			%LET Incubationperiod=1;
			%LET initrecovered=0;
			%LET FATALITYRATE=0;
			
			
			
			%LET HOSP_RATE = %SYSEVALF(&Admission_Rate. * &DiagnosedRate.); /*rate of those infected being admitted (Set to 1.0 for admit fitting)*/
				%LET ICU_RATE = %SYSEVALF(&ICUPercent. * &DiagnosedRate.);
				%LET VENT_RATE = %SYSEVALF(&VentPErcent. * &DiagnosedRate.);
			* calculated parameters used in models;
/* 			%let I=5; /*Static entry admission number to allow fitting  */
				%LET I = %SYSEVALF(&KnownAdmits. / 
											&MarketSharePercent. / 
											(&Admission_Rate. * &DiagnosedRate.));
/* the following is specific to CCF coding and included prior to the %EasyRun Macro */
/* mock daily admissions replacing the Filepath/DailyAdmissions.csv import */
data dailyadmits;
  do i = 0 to 60;
    date = '12MAR2020'd + i + 1;
    UHCCFMerge_Admits = round(2 + 0.35*i + 3*sin(i/4));
    output;
  end;
  format date date9.;
  drop i;
run;
	data work.dailyAdmitCumSum;
	set work.dailyadmits;
	CUMULATIVE_CASE_COUNT +UHCCFMerge_Admits;
	keep CUMULATIVE_CASE_COUNT date;
	where date>'12MAR2020'd and Date<'17NOV2020'd;
	;run;
DATA DINIT(Label="Initial Conditions of Simulation"); 
					FORMAT DATE DATE9.; 
					DO TIME = 0 TO 465; 
						S_N = &Population.;
/* 						E_N = 0; */
						I_N = &I. / 1;
						R_N = 0;
						
						DATE = '13MAR2020'd + TIME;
						OUTPUT; 
					END; 
				RUN;
	
			
/* stand-in for the PROC MODEL SOLVE output: a daily SIR path over the DINIT grid */
data TMODEL_SEIR_FIT_I;
  set DINIT;
  retain S I R;
  if _n_=1 then do; S=S_N; I=I_N; R=R_N; end;
  else do;
    beta=0.30/&Population.; gamma=1/&RecoveryDays.;
    newinf=beta*S*I; S=S-newinf; I=I+newinf-gamma*I; R=R+gamma*I;
  end;
  S_N=S; I_N=I; R_N=R;
  _ERRORS_=0; _MODE_='SIMULATE'; _TYPE_='PREDICT';
  keep TIME S_N I_N R_N _ERRORS_ _MODE_ _TYPE_;
run;

/*This one will be for splitting scenarios and oscilation*/

		DATA Store.TMODEL_SEIR_FIT_I;
					FORMAT ModelType $30.DATE ADMIT_DATE DATE9. Scenarioname $30. ScenarioNameUnique $100.;
					ModelType="TMODEL - SEIR - FIT";
					LABEL HOSPITAL_OCCUPANCY="Hospital Occupancy" ICU_OCCUPANCY="ICU Occupancy" VENT_OCCUPANCY="Ventilator Utilization"
						ECMO_OCCUPANCY="ECMO Utilization" DIAL_OCCUPANCY="Dialysis Utilization";
					RETAIN LAG_S LAG_I LAG_R LAG_N CUMULATIVE_SUM_HOSP CUMULATIVE_SUM_ICU CUMULATIVE_SUM_VENT CUMULATIVE_SUM_ECMO CUMULATIVE_SUM_DIAL Cumulative_sum_fatality
						CUMULATIVE_SUM_MARKET_HOSP CUMULATIVE_SUM_MARKET_ICU CUMULATIVE_SUM_MARKET_VENT CUMULATIVE_SUM_MARKET_ECMO CUMULATIVE_SUM_MARKET_DIAL cumulative_Sum_Market_Fatality;
					LAG_S = S_N; 
					LAG_E = E_N; 
					LAG_I = I_N; 
					LAG_R = R_N; 
					LAG_N = N; 
					SET TMODEL_SEIR_FIT_I(RENAME=(TIME=DAY) DROP=_ERRORS_ _MODE_ _TYPE_);
					N = SUM(S_N, E_N, I_N, R_N);
					SCALE = LAG_N / N;
				/* START: Common Post-Processing Across each Model Type and Approach */
					NEWINFECTED=LAG&IncubationPeriod(SUM(LAG(SUM(S_N,E_N)),-1*SUM(S_N,E_N)));
					IF NEWINFECTED < 0 THEN NEWINFECTED=0;
	HOSP = NEWINFECTED * &HOSP_RATE. * &MarketSharePercent.; 
	Hosp=Hosp+0;
					ICU = NEWINFECTED * &ICU_RATE. * &MarketSharePercent. * &HOSP_RATE.;
					VENT = NEWINFECTED * &VENT_RATE. * &MarketSharePercent. * &HOSP_RATE.;
					ECMO = NEWINFECTED * &ECMO_RATE. * &MarketSharePercent. * &HOSP_RATE.;
					DIAL = NEWINFECTED * &DIAL_RATE. * &MarketSharePercent. * &HOSP_RATE.;
					Fatality = NEWINFECTED * &FatalityRate * &MarketSharePercent. * &HOSP_RATE.;
					MARKET_HOSP = NEWINFECTED * &HOSP_RATE.;
					MARKET_ICU = NEWINFECTED * &ICU_RATE. * &HOSP_RATE.;
					MARKET_VENT = NEWINFECTED * &VENT_RATE. * &HOSP_RATE.;
					MARKET_ECMO = NEWINFECTED * &ECMO_RATE. * &HOSP_RATE.;
					MARKET_DIAL = NEWINFECTED * &DIAL_RATE. * &HOSP_RATE.;
					Market_Fatality = NEWINFECTED * &FatalityRate. * &HOSP_RATE.;
					CUMULATIVE_SUM_HOSP + HOSP;
					CUMULATIVE_SUM_ICU + ICU;
					CUMULATIVE_SUM_VENT + VENT;
					CUMULATIVE_SUM_ECMO + ECMO;
					CUMULATIVE_SUM_DIAL + DIAL;
					Cumulative_sum_fatality + Fatality;
					CUMULATIVE_SUM_MARKET_HOSP + MARKET_HOSP;
					CUMULATIVE_SUM_MARKET_ICU + MARKET_ICU;
					CUMULATIVE_SUM_MARKET_VENT + MARKET_VENT;
					CUMULATIVE_SUM_MARKET_ECMO + MARKET_ECMO;
					CUMULATIVE_SUM_MARKET_DIAL + MARKET_DIAL;
					cumulative_Sum_Market_Fatality + Market_Fatality;
					CUMADMITLAGGED=ROUND(LAG&HOSP_LOS.(CUMULATIVE_SUM_HOSP),1) ;
					CUMICULAGGED=ROUND(LAG&ICU_LOS.(CUMULATIVE_SUM_ICU),1) ;
					CUMVENTLAGGED=ROUND(LAG&VENT_LOS.(CUMULATIVE_SUM_VENT),1) ;
					CUMECMOLAGGED=ROUND(LAG&ECMO_LOS.(CUMULATIVE_SUM_ECMO),1) ;
					CUMDIALLAGGED=ROUND(LAG&DIAL_LOS.(CUMULATIVE_SUM_DIAL),1) ;
					CUMMARKETADMITLAG=ROUND(LAG&HOSP_LOS.(CUMULATIVE_SUM_MARKET_HOSP));
					CUMMARKETICULAG=ROUND(LAG&ICU_LOS.(CUMULATIVE_SUM_MARKET_ICU));
					CUMMARKETVENTLAG=ROUND(LAG&VENT_LOS.(CUMULATIVE_SUM_MARKET_VENT));
					CUMMARKETECMOLAG=ROUND(LAG&ECMO_LOS.(CUMULATIVE_SUM_MARKET_ECMO));
					CUMMARKETDIALLAG=ROUND(LAG&DIAL_LOS.(CUMULATIVE_SUM_MARKET_DIAL));
					ARRAY FIXINGDOT _NUMERIC_;
					DO OVER FIXINGDOT;
						IF FIXINGDOT=. THEN FIXINGDOT=0;
					END;
					HOSPITAL_OCCUPANCY= ROUND(CUMULATIVE_SUM_HOSP-CUMADMITLAGGED,1) /*REMOVING STARTING CENSUS CONSTANT*/;
					ICU_OCCUPANCY= ROUND(CUMULATIVE_SUM_ICU-CUMICULAGGED,1);
					VENT_OCCUPANCY= ROUND(CUMULATIVE_SUM_VENT-CUMVENTLAGGED,1);
					ECMO_OCCUPANCY= ROUND(CUMULATIVE_SUM_ECMO-CUMECMOLAGGED,1);
					DIAL_OCCUPANCY= ROUND(CUMULATIVE_SUM_DIAL-CUMDIALLAGGED,1);
					Deceased_Today = Fatality;
					Total_Deaths = Cumulative_sum_fatality;
					MedSurgOccupancy=Hospital_Occupancy-ICU_Occupancy;
					MARKET_HOSPITAL_OCCUPANCY= ROUND(CUMULATIVE_SUM_MARKET_HOSP-CUMMARKETADMITLAG,1);
					MARKET_ICU_OCCUPANCY= ROUND(CUMULATIVE_SUM_MARKET_ICU-CUMMARKETICULAG,1);
					MARKET_VENT_OCCUPANCY= ROUND(CUMULATIVE_SUM_MARKET_VENT-CUMMARKETVENTLAG,1);
					MARKET_ECMO_OCCUPANCY= ROUND(CUMULATIVE_SUM_MARKET_ECMO-CUMMARKETECMOLAG,1);
					MARKET_DIAL_OCCUPANCY= ROUND(CUMULATIVE_SUM_MARKET_DIAL-CUMMARKETDIALLAG,1);	
					Market_Deceased_Today = Market_Fatality;
					Market_Total_Deaths = cumulative_Sum_Market_Fatality;
					Market_MEdSurg_Occupancy=Market_Hospital_Occupancy-MArket_ICU_Occupancy;
					DATE = &DAY_ZERO. + round(DAY,1);
					ADMIT_DATE = SUM(DATE, &IncubationPeriod.);
					LABEL
						ADMIT_DATE = "Date of Admission"
						DATE = "Date of Infection"
						DAY = "Day of Pandemic"
						HOSP = "New Hospitalized Patients"
						HOSPITAL_OCCUPANCY = "Current Hospitalized Census"
						MARKET_HOSP = "New Region Hospitalized Patients"
						MARKET_HOSPITAL_OCCUPANCY = "Current Region Hospitalized Census"
						ICU = "New Hospital ICU Patients"
						ICU_OCCUPANCY = "Current Hospital ICU Census"
						MARKET_ICU = "New Region ICU Patients"
						MARKET_ICU_OCCUPANCY = "Current Region ICU Census"
						MedSurgOccupancy = "Current Hospital Medical and Surgical Census (non-ICU)"
						Market_MedSurg_Occupancy = "Current Region Medical and Surgical Census (non-ICU)"
						VENT = "New Hospital Ventilator Patients"
						VENT_OCCUPANCY = "Current Hospital Ventilator Patients"
						MARKET_VENT = "New Region Ventilator Patients"
						MARKET_VENT_OCCUPANCY = "Current Region Ventilator Patients"
						DIAL = "New Hospital Dialysis Patients"
						DIAL_OCCUPANCY = "Current Hospital Dialysis Patients"
						MARKET_DIAL = "New Region Dialysis Patients"
						MARKET_DIAL_OCCUPANCY = "Current Region Dialysis Patients"
						ECMO = "New Hospital ECMO Patients"
						ECMO_OCCUPANCY = "Current Hospital ECMO Patients"
						MARKET_ECMO = "New Region ECMO Patients"
						MARKET_ECMO_OCCUPANCY = "Current Region ECMO Patients"
						Deceased_Today = "New Hospital Mortality: Fatality=Deceased_Today"
						Fatality = "New Hospital Mortality: Fatality=Deceased_Today"
						Total_Deaths = "Cumulative Hospital Mortality"
						Market_Deceased_Today = "New Region Mortality"
						Market_Fatality = "New Region Mortality"
						Market_Total_Deaths = "Cumulative Region Mortality"
						N = "Region Population"
						S_N = "Current Susceptible Population"
						E_N = "Current Exposed Population"
						I_N = "Current Infected Population"
						R_N = "Current Recovered Population"
						NEWINFECTED = "New Infected Population"
						ModelType = "Model Type Used to Generate Scenario"
						SCALE = "Ratio of Previous Day Population to Current Day Population"
						ScenarioIndex = "Scenario ID: Order"
						ScenarioSource = "Scenario ID: Source (BATCH or UI)"
						ScenarioUser = "Scenario ID: User who created Scenario"
						ScenarioNameUnique = "Unique Scenario Name"
						Scenarioname = "Scenario Name"
						;
				/* END: Common Post-Processing Across each Model Type and Approach */
					DROP LAG:  ;
					/*Hosp=Hosp+5.53;*/ /*STATIC ADDITION */
				RUN;
/* listing of a few of the computed census columns */
proc print data=store.TMODEL_SEIR_FIT_I(firstobs=30 obs=40);
  var DAY DATE NEWINFECTED HOSPITAL_OCCUPANCY ICU_OCCUPANCY VENT_OCCUPANCY;
run;
