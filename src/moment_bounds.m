function B=moment_bounds(out)
% Rational certificate for exact JLM series truncation. No Airy zero data.
% Symbolic Math Toolbox is required. Decimal displays follow exact tests.
if ~isfolder(out), mkdir(out); end
n=sym(16384); one=sym(1); c=63*one/50;
piLower=333*one/106;
% Machin's identity and alternating arctangent series.
x=one/5;
machin=16*(x-x^3/3+x^5/5-x^7/7)-4*one/239;
assert(isAlways(machin > piLower) && isAlways(c^3>2));
A=11483*one/10^14; L=one/10^16; U=one/(3*n^3);
% A^6 bounds the sixth power of 2*cbrt(2)*sqrt(pi)*(3*pi*K/2)^(-13/6).
assert(isAlways(A^6*3^13*piLower^10*n^13 > 2^21));
assert(isAlways(L^3*11^3*n^11 > 27));
% For both powers the integral-test remainders refer to k>K.
Nalt=A; Nalg=4*c*L;
Malt=2*A; Malg=2*c*((sym(8)/3+4)*L+4*U);
Mfar=4*c*(8*(2+sym(6)/5)/piLower^2)*U;
Mnear=4*c*(4*4*c^2/6)*L;
nClaimed=115*one/10^12; mClaimed=232*one/10^12;
nBound=Nalt+Nalg; mBound=Malt+Malg+Mfar+Mnear;
assert(isAlways(nBound<nClaimed) && isAlways(mBound<mClaimed));
labels=["pi_lower_from_Machin";"c_upper";"alternating_single";"algebraic_single"; ...
    "alternating_double";"algebraic_double";"triangle_far";"triangle_near"; ...
    "single_total";"double_total";"single_bound";"double_bound"];
values=[machin;c;Nalt;Nalg;Malt;Malg;Mfar;Mnear;nBound;mBound;nClaimed;mClaimed];
exact=strings(numel(values),1); displayValue=zeros(size(exact));
for j=1:numel(values)
    exact(j)=string(char(values(j)));
    displayValue(j)=double(values(j));
end
B=table(labels,exact,displayValue,'VariableNames',{'term','exactRational','approximation'});
writetable(B,fullfile(out,'moment_tail_certificate.csv'));
fprintf('K=%d exact rational inequalities passed. Single %.13g < 1.15e-10; double %.13g < 2.32e-10.\n', ...
    double(n),double(nBound),double(mBound));
end
