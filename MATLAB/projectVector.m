
function x = projectVector(Proj, q)
    % προβολή στον μειωμένο χώρο
    q_vec = reshape(q.',[],1);
    x     = Proj.KQ * q_vec ; % reduced
end
