function Nmin = fenske_min_stages(xD, xB, alpha)

Nmin = log((xD / (1 - xD)) * ((1 - xB) / xB)) / log(alpha);
end
