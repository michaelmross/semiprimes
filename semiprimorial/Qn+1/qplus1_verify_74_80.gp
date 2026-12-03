\\ Verify the two additional fixed-offset classifications.
\\ Requires PARI/GP. No FactorDB access or factoring search is needed.
\\ Q_n is reconstructed from the first n semiprimes.
verify() =
{
  my(Q=1, n=0, k=3, N74, N80, a, b, c, d);
  while(n<80, k++; if(bigomega(k)==2, n++; Q*=k; if(n==74,N74=Q+1); if(n==80,N80=Q+1)));
  a=5894624451339708532873277;
  b=4241889120135209746859851778638095207407568436083648675247553869657116561770143176260050879357078034143009345704296213;
  c=105513977163022011927056449079;
  d=40543261411473960235215875597719594045097013787151141075846370318057882364532167821612626022508337152619885157954110718315632519;
  if(a<=1 || b<=1 || a*b!=N74, error("n=74 product mismatch"));
  if(!isprime(a) || !isprime(b), error("n=74 primality check failed"));
  print("VALID n=74 SEMIPRIME");
  if(c<=1 || d<=1 || c*d!=N80, error("n=80 product mismatch"));
  if(!isprime(c) || isprime(d), error("n=80 factor classification failed"));
  print("VALID n=80 NONSEMIPRIME (Omega >= 3)");
  print("BOTH FIXED-OFFSET CLASSIFICATIONS VERIFIED");
};
iferr(verify(), E, print(E); quit(1));
quit(0);
