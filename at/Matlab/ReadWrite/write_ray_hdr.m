function fid = write_ray_hdr( rayfil, TITLE, Freq, DepthT, DepthB, Type, Nsx, Nsy, Nsz, Nalpha, Nbeta )

% Write the header of a RAYfil in the format read by read_ray_hdr
% usage: fid = write_ray_hdr( rayfil, TITLE, Freq, Type, Nsx, Nsy, Nsz, Nalpha, Nbeta, DepthT, DepthB )
% where rayfil is the ray file (extension is optional)
% e.g. fid = write_ray_hdr( 'foo', 'My run', 50, 'rz', 1, 1, 1, 101, 1, 0, 5000 )
%
% Type is 'rz' (2D) or 'xyz' (3D)
% The file is left open and fid is returned so that the rays can be appended;
% the caller must fclose( fid ) when finished.

if ( strcmp( rayfil, 'RAYFIL' ) == 0 && ~contains( rayfil, '.ray' ) )
   rayfil = [ rayfil '.ray' ]; % append extension
end

fid = fopen( rayfil, 'w' );   % open the file for writing
if ( fid == -1 )
   disp( rayfil );
   error( 'Unable to open ray file for writing' );
end

% write header stuff (same order as read_ray_hdr)

fprintf( fid, '''%s''\n',       TITLE );                  % title in quotes
fprintf( fid, '%g\n',           Freq );                   % frequency
fprintf( fid, '%i %i %i\n',     Nsx, Nsy, Nsz );          % number of source x, y, z positions
fprintf( fid, '%i %i\n',        Nalpha, Nbeta );          % number of beam angles
fprintf( fid, '%g\n',           DepthT );                 % top depth
fprintf( fid, '%g\n',           DepthB );                 % bottom depth
fprintf( fid, '''%s''\n',       Type );                   % coordinate type in quotes
