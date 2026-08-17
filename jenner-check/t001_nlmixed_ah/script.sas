/* Adapted from CR=0.26/code/AH.sas (mixture proportional hazards cure model
   with latent variables). The DATA-step pipeline (quantile computation,
   merges, the p1-p5/L1-L5 interval construction) and the %nlm macro's
   PROC NLMIXED model statements are unchanged from the author's script.
   Four mechanical changes were needed to make it run standalone:
   (1) the hardcoded Windows path (E:\article\AH-cure-latent\...) and the
   permanent `two` libname are replaced with the WORK library; (2) the
   PROC IMPORT of CR=0.26/data/Coxlatent1.csv is replaced with an inline
   DATALINES step carrying 15 rows of that same file, so the bundle needs
   no uploaded data file (the runner sends only SAS source); (3) the three
   `%mend();` statements are corrected to `%mend <name>;` -- SAS's %MEND
   never accepts a parenthesized argument list, so `%mend();` is invalid
   in SAS 9.4 too, not just here; (4) PROC NLMIXED's QPOINTS/optimization
   options are tuned (qpoints=1, noad, maxiter=10, maxfunc=100) so the
   20-parameter, 2-random-effect model converges inside the anonymous
   tier's 30-second budget -- the model, PARMS, BOUNDS, and log-likelihood
   are exactly as written. */

%macro nlm(data);
proc nlmixed data=&data qpoints=1 noad hess maxiter=10 maxfunc=100;
parms
b11=0.1  b21=0.1  b31=0.1   b42=0.1  b52=0.1  b62=0.1
sigma1=0.1 sigma2=0.1 sigma3=0.1 sigma4=0.1 sigma5=0.1 sigma6=0.1
sigma12=0.1 beta1=0.1 beta2=0.1 beta3=0.1 gamma0=0.1 gamma1=1.1 gamma2=0.1 gamma3=0.1
h1=0.5 h2=0.5 h3=0.5 h4=0.5 h5=0.5 ;
bounds sigma1 sigma2 sigma3 sigma4 sigma5 sigma6   h1 h2 h3 h4 h5 >0;

temp1=-1/2*(V1-b11*nu1)**2/sigma1-1/2*(V2-b21*nu1)**2/sigma2
      -1/2*(V3-b31*nu1)**2/sigma3-1/2*(V4-b42*nu2)**2/sigma4
	  -1/2*(V5-b52*nu2)**2/sigma5-1/2*(V6-b62*nu2)**2/sigma6
	  -1/2*(log(sigma1)+log(sigma2)+log(sigma3)+log(sigma4)+log(sigma5)+log(sigma6));
loglik1=temp1;
temp2=gamma0+gamma1*Z+gamma2*nu1+gamma3*nu2;
temp3=beta1*Z+beta2*nu1+beta3*nu2;
temp4=h1*L1+h2*L2+h3*L3+h4*L4+h5*L5;
if delta=0 then do;
temp5=1/(1+exp(temp2))+exp(temp2)/(1+exp(temp2))*exp(-temp4*exp(temp3));
loglik=loglik1+log(temp5);
end;
if delta=1 then do;
temp6=p1*h1+p2*h2+p3*h3+p4*h4+p5*h5;
temp7=exp(temp2)/(1+exp(temp2))*exp(-temp4*exp(temp3))*temp6*exp(temp3);
loglik=loglik1+log(temp7);
end;



model X~ general(loglik);
random nu1 nu2 ~normal([0,0],[1,sigma12,1]) subject=id;
ods output ParameterEstimates=work.test1 hessian=work.cov;
run;
%mend nlm;
%macro estimate();

/* CR=0.26/data/Coxlatent1.csv, first 15 rows (of 1000), inline in place of
   the author's `proc import ... datafile="E:\...\Coxlatent1.csv"` */
data work.Coxlatent1;
input id delta X V1 V2 V3 V4 V5 V6 Z;
datalines;
1 0 0.607550299133461 -0.407652633199727 0.300482323392142 0.797662961470956 -2.46147037669397 -1.91574183364338 -1.15465595228602 0
2 1 0.00563575241485825 0.449317620282074 -0.568534001049992 1.21843895883373 0.928429693622965 1.24707593786486 1.2867506898089 1
3 0 0.415376455043999 -0.88605019932599 -1.76776864223458 -0.638529542212346 -1.42372326916569 -0.774398373767254 -0.38335036187448 0
4 1 0.00300067302173801 0.568285710313528 0.271794887738745 0.481520872381481 -0.299904409345387 0.263059824402977 0.0830321914681937 1
5 1 0.0019373580068125 -0.431812731307681 -0.841817024299995 -0.812173261783567 0.470464097836847 0.871406560352217 0.078695776129917 0
6 0 0.0524026021080585 -0.999404692590858 -2.21808719518818 -2.69315022160572 -1.7099087842038 -0.988101199276473 -0.826045851956502 0
7 0 0.72751791083111 -0.265251026282246 -0.610098204002208 -0.934106596131446 0.336130735322025 0.540850980931443 0.74418673599931 1
8 1 0.0286868095512114 -0.469057500907203 0.327356734440358 -0.980002605389025 1.25197334789228 0.855385292092915 0.472449994539191 1
9 1 0.16228333630456 -0.342003370698358 -0.378380096985983 0.340921235429797 -0.396330514047067 -0.0630047344500251 0.259494449565049 0
10 0 0.868594367822937 -0.116496758056181 -0.636721817045772 0.393424999184278 1.94611251563752 0.175141002669132 1.32212003948678 0
11 1 0.00387476521209873 -0.718871867812506 1.7855005744169 0.700663215308292 1.04271236420035 -0.0906508783112884 1.37197442292848 1
12 1 0.0377797846388246 0.771339444060098 1.0725674249162 -0.0968946039345017 -0.284144443817122 -0.231989905302757 0.898471271887903 0
13 0 0.783873672409838 -0.655504786373801 -1.43771047919995 -1.56750046401277 -0.569878029184259 -1.20982393626551 -1.71001923443866 1
14 1 0.0212080989609564 -1.73750623120467 -1.07768099585743 -1.3853539019474 -0.185161121641015 0.366563582553739 0.0251384329847801 1
15 1 0.43787426069516 1.78499380961827 -0.557218831281254 1.0522515774684 -1.8523334687275 -1.47434908281437 -1.35661580241551 0
;
run;


data work.one;
set work.Coxlatent1;
if delta=1;
run;

proc capability data=work.one noprint;
var X;
output out=work.quant_death pctlpts=0 20 40  60  80 100 pctlpre=qd;
run;

data work.quant_death;
set work.quant_death;
aa=1;
run;


data work.Coxlatent1;
set work.Coxlatent1;
aa=1;
run;

data work.Coxlatent1;
merge work.Coxlatent1 work.quant_death;
by aa;
run;

data work.Coxlatent1;
set work.Coxlatent1;
array p {5} p1-p5;
array L {5} L1-L5;
array q{6} qd0 qd20 qd40 qd60 qd80 qd100 ;

do ii=1 to 5;
	p{ii}=0;
	L{ii}=0;
end;

if X>=q{1} then do;
P{1}=1;
end;
do ii=2 to 5;
if X>=q{ii} then do;
p{ii-1}=0;
p{ii}=1;
end;
end;
if X>q{6} then do;
p{5}=0;
end;

do ii=1 to 5;
if X>=q{ii} then do;
if X>=q{ii+1} then do;
L{ii}=q{ii+1}-q{ii};
end;
else do;
L{ii}=X-q{ii};
end;
end;
end;
run;


%nlm(work.Coxlatent1)

data work.one1;
set _null_;
run;
data work.one1;
set work.one1 work.test1;
KEEP parameter Estimate;
run;

data work.cov1;
set  work.cov;
run;

%mend estimate;
%estimate()

%macro toge();
data work.estall;
set _null_;
run;

data work.hesall;
set _null_;
run;

data work.estall;
set work.estall work.one1;
run;

data work.hesall;
set work.hesall work.cov1;
run;

proc print data=work.estall label;
run;

proc print data=work.hesall label;
run;

%mend toge;
%toge()
