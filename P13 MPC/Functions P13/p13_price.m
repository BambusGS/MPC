function c = p13_price(eco, t)
% P13_PRICE  Unit pumping cost c(t) at the times t (row vector). The block
%   profile eco.cBlocks repeats with period numel(cBlocks)*tBlock.
    idx = mod(floor(t/eco.tBlock), numel(eco.cBlocks)) + 1;
    c = eco.cBlocks(idx);
end
