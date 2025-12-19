function Phi_list = build_Phi_list_from_theta(theta, L, Me)
    Phi_list = cell(1,L);
    p = 1;
    for l=1:L
        th = theta(p:p+Me-1);
        Phi_list{l} = diag(exp(1i*th));
        p = p + Me;
    end
end
