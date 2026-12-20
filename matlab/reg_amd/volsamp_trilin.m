function  volr = volsamp_trilin(vol,indmat1,indmat2,indmat3)

dims = size(vol);
volr = zeros(size(indmat1));;
indmat = double([indmat1(:) indmat2(:) indmat3(:) ones(length(indmat1(:)),1)]);
volr(:) = single(volgetvxlsvalMEX(indmat, dims, double(vol), eye(4),  1, 1));

