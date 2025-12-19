function theta = extract_theta_from_Phi_list(Phi_list, L, Me)
    theta = zeros(L*Me,1);
    p = 1;
    for l=1:L
        diag_e = diag(Phi_list{l});
        theta(p:p+Me-1) = angle(diag_e);
        p = p + Me;
    end
end
