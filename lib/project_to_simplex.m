function p = project_to_simplex(p, Ptot)
    s = sum(p);
    if s<=0, p(:) = Ptot/numel(p); return; end
    p = p * (Ptot/s);
end