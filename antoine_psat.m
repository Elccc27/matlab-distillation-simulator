function P = antoine_psat(compound, T)

if strcmpi(compound, 'benzene')
    A = 6.90565; B = 1211.033; C = 220.790;
elseif strcmpi(compound, 'toluene')
    A = 6.95464; B = 1344.8; C = 219.482;
else
    error('antoine_psat: unknown compound "%s". Use benzene or toluene.', compound);
end

P = 10^(A - B / (T + C));
end
