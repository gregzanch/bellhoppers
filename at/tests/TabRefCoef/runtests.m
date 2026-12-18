% Tabulated Reflection Coefficient test cases
% Note that KRAKEN (vs. KRAKENC) cannot use a tabulated reflection coefficient

% In an earlier version I had a false bottom to make sure there was at
% least one acoustic medium.
% It turns out that BOUNCE works correctly with zero acoustic media
%
% However, the false bottom causes oscillations in the f, g terms in the
% internal reflection coefficient (IRC). These are theoretically irrelevant since
% f, g can be scaled by an arbitrary number (only their ration matters).
% However, the oscillations affect the accuracy in the interpolation.
% As a result, KRAKENC seems to show sensitivity to bounce parameters in the case of an
% IRC. Secant root finder frequently only finds the first 5 modes.

% mbp

bounce( 'neggradB' )   % make the tabulated reflection coefficient

%%

% KRAKENC runs
krakenc( 'neggradC_geo' )   % reference solution (full geoacoustic bottom)
plotshd( 'neggradC_geo.shd.mat', 3, 1, 1 )
caxisrev( [ 60 130 ] )

copyfile( 'neggradB.brc', 'neggradC_brc.brc' )  % for KRAKENC input
krakenc( 'neggradC_brc' )   % using the BRC file
plotshd( 'neggradC_brc.shd.mat', 3, 1, 2 )
caxisrev( [ 60 130 ] )

copyfile( 'neggradB.irc', 'neggradC_irc.irc' )  % for KRAKENC input
krakenc( 'neggradC_irc' )   % using the IRC file
plotshd( 'neggradC_irc.shd.mat', 3, 1, 3 )
caxisrev( [ 60 130 ] )
%%
% SCOOTER runs

scooter( 'neggradS_geo' )   % reference solution (full geoacoustic bottom)
plotshd( 'neggradS_geo.shd.mat', 3, 1, 1 )
caxisrev( [ 60 130 ] )

movefile( 'neggradB.brc', 'neggradS_brc.brc' )  % for KRAKENC input
scooter( 'neggradS_brc' )   % using the BRC file
plotshd( 'neggradS_brc.shd.mat', 3, 1, 2 )
caxisrev( [ 60 130 ] )

copyfile( 'neggradB.irc', 'neggradS_irc.irc' )  % for KRAKENC input
scooter( 'neggradS_irc' )   % using the IRC file
plotshd( 'neggradS_irc.shd.mat', 3, 1, 3 )
caxisrev( [ 60 130 ] )
