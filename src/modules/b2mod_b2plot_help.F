      module b2mod_b2plot_help
      use b2mod_types
      use b2mod_constants

      integer nlabels,nfns,nsparameters,nconstants
      integer nwlabels,nelabels,nwfns,ntrgfns
      parameter(nlabels=526,nfns=242,nsparameters=35,nelabels=51,
     *     nconstants=10,nefns=50,nwfns=64,nwlabels=186,ntrgfns=89)

      integer, save ::
     * dimensions(nlabels), wdimensions(nwlabels), edimensions(nelabels)
      real (kind=R8), save ::
     * constant_value(nconstants)

      character*8, save ::
     *  labels(nlabels), fns(nfns),
     *  elabels(nelabels), efns(nefns),
     *  wlabels(nwlabels), wfns(nwfns), trgfns(ntrgfns),
     *  sparameters(nsparameters), constant_name(nconstants)
      character*64, save ::
     *  descriptions(nlabels), wdescriptions(nwlabels),
     *  edescriptions(nelabels)

      data labels(1:50) /
     1  'pit' , 'bx'  , 'by'  , 'bz'  , 'bb'  ,
     2  'b'   , 'na'  , 'ua'  , 'vv'  , 'ww'  ,
     3  'te'  , 'ti'  , 'pr'  , 'ne'  , 'po'  ,
     4  'dfhe', 'dfhi', 'dhet', 'dhit', 'dfhj',
     5  'dfch', 'dfna', 'dfmo', 'dfhm', 'dfhp',
     6  'zeff', 'up'  , 'fnax', 'fnay', 'fmox',
     7  'fmoy', 'fhex', 'fhey', 'fhetx','fhety',
     8  'fhix', 'fhiy', 'fhitx','fhity','fhmx',
     9  'fhmy', 'fhpx', 'fhpy', 'fhjx', 'fhjy',
     *  'fhtx', 'fhty', 'cvsx', 'cvsy', 'ebld'/
      data labels(51:100) /
     1  'ebls', 'ebal', 'pbal', 'hx'  , 'hy'  ,
     2  'hy1' , 'sx'  , 'sy'  , 'vol' , 'mach',
     3  'ehx' , 'ehy' , 'dab2', 'dmb2', 'ahal',
     4  'mhal', 'rqae', 'rsai', 'rsan', 'rsam',
     5  'rran', 'rrai', 'rram', 'rcxn', 'rcxi',
     6  'rcxm', 'b2br', 'fetx', 'fety', 'tab2',
     7  'tmb2', 'rfla', 'rflm', 'refa', 'refm',
     8  'pfla', 'pflm', 'pefa', 'pefm', 'mch2',
     9  'mi'  , 'zi'  , 'zn'  , 'fmx' , 'fmy' ,
     *  'p*'  , 'conn', 'cr'  , 'cz'  , 'na0' /
      data labels(101:150) /
     1  'te0' , 'ti0' , 'ua0' , 'po0' , 'smpr',
     2  'smpt', 'smfr', 'pot' , 'poti', 'pot*',
     3  'smp' , 'nreg', 'smo' , 'smq' , 'smaf',
     4  'smag', 'smav', 'rco' , 'rmo' , 'rmt' ,
     5  'ree' , 'rei' , 'rpo' , 'cpa' , 'cua' ,
     6  'cut' , 'cte' , 'cti' , 'cpo' , 'ixlt',
     7  'ixeq', 'ixgt', 'iylt', 'iyeq', 'iygt',
     8  'islt', 'iseq', 'isgt', 'q'   , 's'   ,
     9  'alph', 'd'   , 'dp'  , 'kye' , 'kyi' ,
     *  'kyi0', 'vlax', 'vlay', 'visc', 'bvis'/
      data labels(151:200) /
     1  'sig' , 'alf' , 'fchx', 'fchy', 'ud'  ,
     2  'vd'  , 'vadia.x','vadia.y','wadia.x','wadia.y',
     3  'vexb.x','vexb.y','cd'  , 'dd'  , 'niso',
     4  'ix'  , 'iy'  , 'iix' , 'iiy' , 'lix' ,
     5  'liy' , 'rix' , 'riy' , 'bix' , 'biy' ,
     6  'tix' , 'tiy' , 'rlcl', 'gdcl', 'dib2',
     7  'tib2', 'brna', 'brmo', 'brhe', 'brhi',
     8  'brch', 'bcna', 'bcmo', 'bche', 'bchi',
     9  'bcch', 'dvue', 'dvua', 'exbe', 'exba',
     *  'visa', 'joul', 'fraa', 'str' , 'ke'  /
      data labels(201:250) /
     1  'facdrift', 'fac_ExB' , 'fac_vis' , 'xymap'   , 'fnax32'  ,
     2  'fnay32'  , 'fnax52'  , 'fnay52'  , 'fnix32'  , 'fniy32'  ,
     3  'fnix52'  , 'fniy52'  , 'fnex32'  , 'fney32'  , 'fnex52'  ,
     4  'fney52'  , 'fchx32'  , 'fchy32'  , 'fchx52'  , 'fchy52'  ,
     5  'exna'    , 'exmo'    , 'exhe'    , 'exhi'    , 'exch'    ,
     6  'b2ra'    , 'mach4'   , 'fle'     , 'fli'     , 'nflfnax' ,
     7  'nflfnay' , 'nflfhix' , 'nflfhiy' , 'flvisc'  , 'sna'     ,
     8  'she'     , 'shi'     , 'sch'     , 'crx'     , 'cry'     ,
     9  'nh'      , 'qz0'     , 'qz1'     , 'sxperp'  , 'ue'      ,
     *  'fchp'    , 'za2'     , 'freg'    , 'flbl'    , 'b2espcr' /
      data labels(251:300) /
     1  'qc'      , 'bc'      , 'ceqp'    , 'sne'     , 'brne'    ,
     2  'bcne'    , 'exne'    , 'dnneo'   , 'chineo'  , 'vnneo'   ,
     3  'vwneo'   , 'lnn'     , 'ltt'     , 'nuab'    , 'nua'     ,
     4  'nustar'  , 'vth'     , 'rhol'    , 'deltal'  , 'wb'      ,
     5  'deltaw'  , 'deltawn' , 'deltawt' , 'omega'   , 'deltab'  ,
     6  'deltapar', 'chhichii', 'ne0'     , 'ni0'     , 'za_ext'  ,
     7  'za2_ext' , 'na_ext'  , 'mi_ext'  , 'ua_ext'  , 'ta_ext'  ,
     8  'ne_ext'  , 'bmna'    , 'bmne'    , 'bmmo'    , 'bmhe'    ,
     9  'bmhi'    , 'bmch'    , 'fax_ext' , 'fay_ext' , 'lnlam'   ,
     *  'zn_ext'  , 'rc'      , 'srcml'   , 'edissml' , 'neutrad' /
      data labels(301:350) /
     1  'fnaxnodr', 'fnaynodr', 'ne2'     , 'smth'    , 'ixle'    ,
     2  'ixge'    , 'iyle'    , 'iyge'    , 'isle'    , 'isge'    ,
     3  'smcf'    , 'fnaxmdf' , 'fnaymdf' , 'fhexmdf' , 'fheymdf' ,
     4  'fhixmdf' , 'fhiymdf' , 'fhexps'  , 'fheyps'  , 'fhixps'  ,
     5  'fhiyps'  , 'fnaxps'  , 'fnayps'  , 'fnaxfcor', 'fnayfcor',
     6  'fnaxhe'  , 'fnayhe'  , 'fchxvisq', 'fchyvisq', 'fchxinrt',
     7  'fchyinrt', 'vedia.x' , 'vedia.y' , 'veexb.x' , 'veexb.y' ,
     8  'ixne'    , 'iyne'    , 'isne'    , 'ni'      , 'sz'      ,
     9  'fluce'   , 'fluci'   , 'flucv'   , 'flucs'   , 'fluca'   ,
     *  'flke'    , 'flki'    , 'flal'    , 'flalc'   , 'b2eatcr' /
      data labels(351:400) /
     1  'fnex'    , 'fney'    , 'psi'     , 'ffbz'    , 'pz'      ,
     2  'molrad'  , 'ionrad'  , 'tn'      , 'kt'      , 'zt'      ,
     3  'fcxviskt', 'fcyviskt', 'fnnx32'  , 'fnny32'  , 'fnnx52'  ,
     4  'fnny52'  , 'fktx'    , 'fkty'    , 'fztx'    , 'fzty'    ,
     5  'shn'     , 'skt'     , 'szt'     , 'rkt'     , 'rzt'     ,
     6  'ckt'     , 'czt'     , 'ren'     , 'ctn'     , 'kyn0'    ,
     7  'dkt'     , 'dzt'     , 'dfhn'    , 'dfkt'    , 'dfzt'    ,
     8  'bchn'    , 'bckt'    , 'bczt'    , 'brhn'    , 'brkt'    ,
     9  'brzt'    , 'tn0'     , 'kt0'     , 'zt0'     , 'fnnx'    ,
     *  'fnny'    , 'fhnx'    , 'fhny'    , 'ift'     , 'iclt'    /
      data labels(401:416) /
     1  'icle'    , 'iceq'    , 'icne'    , 'icge'    , 'icgt'    ,
     2  'ifeq'    , 'iveq'    , 'ic'      , 'iimp'    , 'iomp'    ,
     3  'clbl'    , 'tlbl'    , 'bdcl'    , 'npcl'    , 'colle'   ,
     4  'colli'   /
      data labels(417:429) /
     1  'ro'      , 'wpe'     , 'wce'     , 'wci'     , 'vthe'    ,
     2  'vthi'    , 'valfven' , 'fchxvspa', 'fchyvspa', 'fchxvspe',
     3  'fchyvspe', 'fchxn'   , 'fchyn'   /
      data labels(430:479) /
     1  'fnaxpll'  , 'fnaypll'  , 'fnaxpnch' , 'fnaypnch' , 'fnaxecrb' ,
     2  'fnayecrb' , 'fnaxdia'  , 'fnaydia'  , 'fnaxch'   , 'fnaych'   ,
     3  'fnaxnanm' , 'fnaynanm' , 'fnaxpanm' , 'fnaypanm' , 'fmoxflua' ,
     4  'fmoyflua' , 'fmoxcvsa' , 'fmoycvsa' , 'fmoxhybr' , 'fmoyhybr' ,
     5  'fhexconv' , 'fheyconv' , 'fhexcond' , 'fheycond' , 'fhexthj'  ,
     6  'fheythj'  , 'fhexdia'  , 'fheydia'  , 'fhexstr'  , 'fheystr'  ,
     7  'fhixconv' , 'fhiyconv' , 'fhixcond' , 'fhiycond' , 'fhixdia'  ,
     8  'fhiydia'  , 'fhixstr'  , 'fhiystr'  , 'fhixinrt' , 'fhiyinrt' ,
     9  'fhixvspa' , 'fhiyvspa' , 'fhixvspe' , 'fhiyvspe' , 'fhixvisq' ,
     *  'fhiyvisq' , 'fhixanml' , 'fhiyanml' , 'fhixvskt' , 'fhiyvskt' /
      data labels(480:499) /
     1  'fhixvzh'  , 'fhiyvzh'  , 'snapapl'  , 'snapmpl'  , 'snapipl'  ,
     2  'snapppl'  , 'snacore'  , 'smomapl'  , 'smommpl'  , 'smomipl'  ,
     3  'smomppl'  , 'sheeael'  , 'sheemel'  , 'sheeiel'  , 'sheepel'  ,
     4  'shieapl'  , 'shiempl'  , 'shieipl'  , 'shieppl'  , 'shei'     /
      data labels(500:501) /
     1  'wedia.x'  , 'wedia.y'  /
      data labels(502:503) /
     1  'fntx'     , 'fnty'     /
      data labels(504:507) /
     1  'fchxdia'  , 'fchydia'  , 'fchxanml' , 'fchyanml' /
      data labels(508:509) /
     1  'b2iz'     , 'b2rc'     /
      data labels(510:510) /
     1  'recrad'   /
      data labels(511:515) /
     1  'kpe'      , 'kpi'      , 'sigpar'   , 'alfpar'   , 'vispar'   /
      data labels(516:519) /
     1  'taue'     , 'taui'     , 'taueq'    , 'nustarc'  /
      data labels(520:521) /
     1  'deltabc'  , 'deltparc' /
      data labels(522:525) /
     1  'wpi'      , 'ldebye'   , 'betae'    , 'beta'     /
      data labels(526:526) / 'ebrm' /
      data descriptions(1:10) /
     1    'Pitch',
     2    'b_{x} (T) (poloidal)',
     3    'b_{y} (T)',
     4    'b_{z} (T) (toroidal)',
     5    'bb (T)',
     6    'B (T) (components)',
     7    'Ion density (m^{-3})',
     8    'Parallel velocity (u_{a}) (m.s^{-1})',
     9    'Radial velocity (vv) (m.s^{-1})',
     *    'Toroidal velocity (ww) (m.s^{-1})'/
      data descriptions(11:20) /
     1    'Electron temperature (eV)',
     2    'Ion temperature (eV)',
     3    'Static pressure (Pa)',
     4    'Electron density (m^{-3})',
     5    'Electric potential (V)',
     6    '\mtD\dfhe (W)',
     7    '\mtD\dfhi (W)',
     8    '\mtD\dfhet (W)',
     9    '\mtD\dfhit (W)',
     *    '\mtD\dfhj (W)'/
      data descriptions(21:30) /
     1    '\mtD\dfch (A)',
     2    '\mtD\dfna (particles/s)',
     3    '\mtD\dfmo (N.s)',
     4    '\mtD\dfhm (W)',
     5    '\mtD\dfhp (W)',
     6    'Z_{eff}',
     7    'Poloidal velocity (up) (m.s^{-1})',
     8    'Poloidal particle flux (s^{-1})',
     9    'Radial particle flux (s^{-1})',
     *    'Poloidal flux of parallel momentum (N)'/
      data descriptions(31:40) /
     1    'Radial flux of parallel momentum (N)',
     2    'Poloidal electron energy flux (W)',
     3    'Radial electron energy flux (W)',
     4    'Poloidal electron energy flux [fhetx] (W)',
     5    'Radial electron energy flux [fhety] (W)',
     6    'Poloidal ion energy flux (W)',
     7    'Radial ion energy flux (W)',
     8    'Poloidal ion energy flux [fhitx] (W)',
     9    'Radial ion energy flux [fhity] (W)',
     *    'Poloidal parallel kinetic energy flux (W)'/
      data descriptions(41:50) /
     1    'Radial parallel kinetic energy flux (W)',
     2    'Poloidal potential energy flux (W)',
     3    'Radial potential energy flux (W)',
     4    'Poloidal electrostatic energy flux (W)',
     5    'Radial electrostatic energy flux (W)',
     6    'Poloidal total energy flux (W)',
     7    'Radial total energy flux (W)',
     8    'cvsa_cl_x',
     9    'cvsa_cl_y',
     *    'Energy balance (-divergence of fluxes) (W)'/
      data descriptions(51:60) /
     1    'Energy balance (sources) (W)',
     2    'Energy balance (W)',
     3    'Particle balance (particles)',
     4    'hx (m)',
     5    'hy (m)',
     6    'hy1 (m) (hy corrected)',
     7    'sx (m^{2})',
     8    'sy (m^{2})',
     9    'vol (m^{3})',
     *    'Mach number'/
      data descriptions(61:70) /
     1    'ehx',
     2    'ehy',
     3    'Atomic density (m^{-3})',
     4    'Molecular density (m^{-3})',
     5    'Atomic H-\Ga\R emissivity (photons.m^{-3}.s^{-1})',
     6    'Molecular H-\Ga\R emissivity (photons.m^{-3}.s^{-1})',
     7    'Electron cooling rate (W) [rqahe]',
     8    'Ionisation ion energy losses (W) [rsahi]',
     9    'Ionisation particle losses (s^{-1}) [rsana]',
     *    'Ionisation parallel momentum losses (N) [rsamo]'/
      data descriptions(71:80) /
     1    'Recombination particle losses (s^{-1}) [rrana]',
     2    'Recombination ion energy losses (W) [rrahi]',
     3    'Recombination parallel momentum losses (N) [rramo]',
     4    'Particle neutral losses (s^{-1}) [rcxna]',
     5    'Ion energy neutral losses (W) [rcxhi]',
     6    'Ion parallel momentum neutral losses (N) [rcxmo]',
     7    'Bremsstrahlung losses (W)',
     8    'Total poloidal internal energy flux (W)',
     9    'Total radial internal energy flux (W)',
     *    'Neutral atom temperature (eV)'/
      data descriptions(81:90) /
     1    'Neutral molecule temperature (eV)',
     2    'Radial atomic flux (s^{-1}.m^{-2})',
     3    'Radial molecular flux (s^{-1}.m^{-2})',
     4    'Radial atomic energy flux (W.m^{-2})',
     5    'Radial molecular energy flux (W.m^{-2})',
     6    'Poloidal atomic flux (s^{-1}.m^{-2})',
     7    'Poloidal molecular flux (s^{-1}.m^{-2})',
     8    'Poloidal atomic energy flux (W.m^{-2})',
     9    'Poloidal molecular energy flux (W.m^{-2})',
     *    'Normalised parallel velocity'/
      data descriptions(91:100) /
     1    'Ion mass (kg)',
     2    'Ion charge (e)',
     3    'Nuclear charge (e)',
     4    'Poloidal mass flux (kg/s)',
     5    'Radial mass flux (kg/s)',
     6    'Dynamic plasma pressure (Pa)',
     7    'Connection length (m)',
     8    'CR (m)',
     9    'CZ (m)',
     *    'na at previous time step (m^{-3})'/
      data descriptions(101:110) /
     1    'te at previous time step (eV)',
     2    'ti at previous time step (eV)',
     3    'ua at previous time step (m.s^{-1})',
     4    'po at previous time step (V)',
     5    'Thermal force (proportional to exhp)',
     6    'Thermal force (proportional to T_{i} and T_{e} gradients)',
     7    'Friction force',
     8    'Potential energy (eV) (cum. ionisation energy)',
     9    'Ionisation energy (eV)',
     *    'Ionisation energy (eV) [shifted down one]'/
      data descriptions(111:120) /
     1    'Self-pressure force',
     2    'Volume region index',
     3    'Parallel momentum source (N)',
     4    'Momentum sources from atomic physics (N)',
     5    'Extended friction term (N)',
     6    'Pressure gradient term (N)',
     7    'Additional viscosity term (N)',
     8    'RESCO',
     9    'RESMO',
     *    'RESMT'/
      data descriptions(121:130) /
     1    'RESEE',
     2    'RESEI',
     3    'RESPO',
     4    'CORPA',
     5    'CORUA',
     6    'CORUT',
     7    'CORTE',
     8    'CORTI',
     9    'CORPO',
     *    'ixlt'/
      data descriptions(131:140) /
     1    'ixeq',
     2    'ixgt',
     3    'iylt',
     4    'iyeq',
     5    'iygt',
     6    'islt',
     7    'iseq',
     8    'isgt',
     9    'q',
     *    'Shear'/
      data descriptions(141:150) /
     1'\Ga\R (ratio of pressure gradient to critical ballooning value)',
     2    'D (m^{2}.s^{-1})',
     3    'D_{pa} (m^{2}.s^{-1})',
     4    '\Gv\R_{e} (m^{2}.s^{-1})',
     5    '\Gv\R_{i} (m^{2}.s^{-1})',
     6    '\Gv\R_{i}^{0} (m^{2}.s^{-1})',
     7    'Poloidal pinch velocity (m.s^{-1})',
     8    'Radial pinch velocity (m.s^{-1})',
     9    'Viscosity (m.kg^{-1}.s^{-1})',
     *    'Braams viscosity piece (m.kg^{-1}.s^{-1})'/
      data descriptions(151:160) /
     1   'Anomalous conductivity (mho.m^{-1})',
     2   'Thermo-electric coefficient (mho.m^{-1})',
     3   'Poloidal current (A)',
     4   'Radial current (A)',
     5   'pol comp of the drift velocity [uadia.x] (m.s^{-1})',
     6   'rad comp of the drift velocity [uadia.y] (m.s^{-1})',
     7   'pol comp of div part of ion diamag vel [vadia.x] (m.s^{-1})',
     8   'rad comp of div part of ion diamag vel [vadia.y] (m.s^{-1})',
     9   'pol comp of the total ion diamag vel [wadia.x] (m.s^{-1})',
     *   'rad comp of the total ion diamag vel [wadia.y] (m.s^{-1})'/
      data descriptions(161:170) /
     1    'pol comp of the ion E\mU\dB vel [vaecrb.x] (m.s^{-1})',
     2    'rad comp of the ion E\mU\dB vel [vaecrb.y] (m.s^{-1})',
     3    'fchdia.x',
     4    'fchdia.y',
     5    'Isolated regions',
     6    'ix (normalised)',
     7    'iy (normalised)',
     8    'ix',
     9    'iy',
     *    'leftix'/
      data descriptions(171:180) /
     1    'leftiy',
     2    'rightix',
     3    'rightiy',
     4    'bottomix',
     5    'bottomiy',
     6    'topix',
     7    'topiy',
     8    'Real cells',
     9    'Guard cells',
     *    'Test ion density (m^{-3})'/
      data descriptions(181:190) /
     1    'Test ion temperature (eV)',
     2    'Recycling particle source (#/s^{-1})',
     3    'Recycling parallel momentum source (N)',
     4    'Recycling electron heat source (W)',
     5    'Recycling ion heat source (W)',
     6    'Recycling charge source (A)',
     7    'Boundary particle source (#/s^{-1})',
     8    'Boundary parallel momentum source (N)',
     9    'Boundary electron heat source (W)',
     *    'Boundary ion heat source (W)'/
      data descriptions(191:200) /
     1    'Boundary charge source (A)',
     2    'b2sihs_divue (phm0)',
     3    'b2sihs_divua (phm1)',
     4    'b2sihs_exbe (phm5)',
     5    'b2sihs_exba (phm6)',
     6    'b2sihs_visa (phm2)',
     7    'b2sihs_joule (phm3)',
     8    'b2sihs_fraa (phm4)',
     9    'b2sihs_str (style)',
     *    'Parallel kinetic energy (J)'/
      data descriptions(201:210) /
     1    'facdrift',
     2    'fac_ExB',
     3    'fac_vis',
     4    'xymap',
     5    'Convective poloidal particle flux (s^{-1})',
     6    'Convective radial particle flux (s^{-1})',
     7    'Conductive poloidal particle flux (s^{-1})',
     8    'Conductive radial particle flux (s^{-1})',
     9    'Convective poloidal total ion flux (s^{-1})',
     *    'Convective radial total ion flux (s^{-1})'/
      data descriptions(211:220) /
     1    'Conductive poloidal total ion flux (s^{-1})',
     2    'Conductive radial total ion flux (s^{-1})',
     3    'Convective poloidal electron flux (s^{-1})',
     4    'Convective radial electron flux (s^{-1})',
     5    'Conductive poloidal electron flux (s^{-1})',
     6    'Conductive radial electron flux (s^{-1})',
     7    'Convective poloidal current (A)',
     8    'Convective radial current (A)',
     9    'Conductive poloidal current (A)',
     *    'Conductive radial current (A)'/
      data descriptions(221:230) /
     1    'External particle source (#.s^{-1})',
     2    'External parallel momentum source (N)',
     3    'External electron heat source (W)',
     4    'External ion heat source (W)',
     5    'External charge source (A)',
     6    'Radiation rate (W)',
     7    'Mach number (SOLPS4.0)',
     8    'Electron heat flow flux limit factor',
     9    'Ion heat flux flow limit factor',
     *    'Poloidal neutral particle flux limit factor'/
      data descriptions(231:240) /
     1    'Radial neutral particle flux limit factor',
     2    'Poloidal neutral ion energy flux limit factor',
     3    'Radial neutral ion energy flux limit factor',
     4    'Viscosity flux limit factor',
     5    'Particle source (#.s^{-1})',
     6    'Electron heat source (W)',
     7    'Ion heat source (W)',
     8    'Charge source (A)',
     9    'Corner radial coordinate (m)',
     *    'Corner vertical coordinate (m)'/
      data descriptions(241:250) /
     1    'Hydrogenic atom density (m^{-3})',
     2    'qz0',
     3    'qz1',
     4    'sxperp (m^{2})',
     5    'Parallel electron velocity (u_{e}) (m.s^{-1})',
     6    'Parallel current (A)',
     7    'Squared ion charge (e^{2})',
     8    'Face region index',
     9    'Face label',
     *    'Nuclear sequence index'/
      data descriptions(251:260) /
     1    'qc',
     2    'Boundary condition number',
     3    'ceqp',
     4    'Electron particle source (e)',
     5    'Recycling electron particle source (e.s^{-1})',
     6    'Boundary electron particle source (e.s^{-1})',
     7    'ext_sne',
     8    'Neoclassical particle diffusivity D_{n} (m^{2}.s^{-1})',
     9    'Neoclassical heat conductivity \Gv\R (m^{2}.s^{-1})',
     *    'Neoclassical particle pinch v_{n} (m.s^{-1})'/
      data descriptions(261:270) /
     1    'Neoclassical heat pinch vw (m.s^{-1})',
     2    'Density gradient length (m)',
     3    'Temperature gradient length (m)',
     4    'Two species collision frequency (s^{-1})',
     5    'Total collision frequency (s^{-1})',
     6    'Normalized collisionality',
     7    'Thermal velocity (m.s^{-1})',
     8    'Full-B Larmor radius (m)',
     9    'Ratio of Larmor radius to minimum gradient length',
     *    'Width of the banana orbit (m)'/
      data descriptions(271:280) /
     1    'Ratio of banana width to minimum gradient length',
     2    'Ratio of banana width to density gradient length',
     3    'Ratio of banana width to temperature gradient length',
     4    'Gyro-frequency (rad.s^{-1})',
     5    'Ratio of collision frequency to gyro-frequency',
     6    'Ratio of radial to parallel dynamics',
     7    'Chang-Hinton \Gv\R_{i} (m^{2}/s)',
     8    'ne at previous time step (m^{-3})',
     9    'ni at previous time step (m^{-3})',
     *    'External species charge (e)'/
      data descriptions(281:290) /
     1    'Squared external species charge (e^{2})',
     2    'External species density (m^{-3})',
     3    'External species mass (kg)',
     4    'External species parallel velocity (m.s^{-1})',
     5    'External species temperature (eV)',
     6    'External species associated electron density (m^{-3})',
     7    'Additional particle source (#.s^{-1})',
     8    'Additional electron source (e.s^{-1})',
     9    'Additional parallel momentum source (N)',
     *    'Additional electron heat source (W)'/
      data descriptions(291:300) /
     1    'Additional ion heat source (W)',
     2    'Additional charge source (A)',
     3    'External species poloidal flux (#.s^{-1})',
     4    'External species radial flux (#.s^{-1})',
     5    'ln \GK\R',
     6    'External species nuclear charge (e)',
     7    'Recycling conditions',
     8    'Molecule dissociation rate (#.s^{-1})',
     9    'Power to atoms due to molecule dissociation (W)',
     *    'Power loss due to atom radiation (W)'/
      data descriptions(301:310) /
     1    'Poloidal particle flux without drifts (s^{-1})',
     2    'Radial particle flux without drifts (s^{-1})',
     3    'ne2 (m^{-3})',
     4    'Thermal force (N)',
     5    'ixle',
     6    'ixge',
     7    'iyle',
     8    'iyge',
     9    'isle',
     *    'isge'/
      data descriptions(311:320) /
     1    'Centrifugal force term',
     2    'Modified poloidal particle flux (s^{-1})',
     3    'Modified radial particle flux (s^{-1})',
     4    'Modified poloidal electron heat flux (W)',
     5    'Modified radial electron heat flux (W)',
     6    'Modified poloidal ion heat flux (W)',
     7    'Modified radial ion heat flux (W)',
     8    'Pfirsch-Schlueter poloidal electron heat flux (W)',
     9    'Pfirsch-Schlueter radial electron heat flux (W)',
     *    'Pfirsch-Schlueter poloidal ion heat flux (W)'/
      data descriptions(321:330) /
     1    'Pfirsch-Schlueter radial ion heat flux (W)',
     2    'Pfirsch-Schlueter poloidal particle flux (s^{-1})',
     3    'Pfirsch-Schlueter radial particle flux (s^{-1})',
     4    'Poloidal particle flux with Coriolis term (s^{-1})',
     5    'Radial particle flux with Coriolis term (s^{-1})',
     6    'Poloidal particle flux for heat equations (s^{-1})',
     7    'Radial particle flux for heat equations (s^{-1})',
     8    'Poloidal current due to heat flux viscosity tensor (A)',
     9    'Radial current due to heat flux viscosity tensor (A)',
     *    'Poloidal current due to inertia and gyroviscosity (A)'/
      data descriptions(331:340) /
     1    'Radial current due to inertia and gyroviscosity (A)',
     2    'pol comp of div part of el diamag vel [vedia.x] (m.s^{-1})',
     3    'rad comp of div part of el diamag vel [vedia.y] (m.s^{-1})',
     4    'pol comp of the electron E\mU\dB vel [veecrb.x] (m.s^{-1})',
     5    'rad comp of the electron E\mU\dB vel [veecrb.y] (m.s^{-1})',
     6    'ixne',
     7    'iyne',
     8    'isne',
     9    'Total density (m^{-3})',
     *    'sz (m^{2})'/
      data descriptions(341:350) /
     1    'Electron heat diffusivity Luciani flux limit factor',
     2    'Ion heat diffusivity Luciani flux limit factor',
     3    'Viscosity Luciani flux limit factor',
     4    'Electric conductivity Luciani flux limit factor',
     5    'Thermo-electric Luciani flux limit factor',
     6    'Electron heat diffusivity classical flux limit factor',
     7    'Ion heat diffusivity classical flux limit factor',
     8    'Thermo-electric classical flux limit factor',
     9    'Thermo-electric coefficient limit factor',
     *    'Eirene atomic species index'/
      data descriptions(351:360) /
     1    'Poloidal electron flux (s^{-1})',
     2    'Radial electron flux (s^{-1})',
     3    'Poloidal magnetic flux function (Wb)',
     4    'Toroidal magnetic flux function (Wb/m)',
     5    'Plasma pressure (Pa)',
     6    'Power loss due to molecule radiation (W)',
     7    'Power loss due to molecular ion radiation (W)',
     8    'Fluid neutral temperature (eV)',
     9    'E\mU\dB turbulent kinetic energy (eV)',
     *    'E\mU\dB turbulent enstrophy (s^{-2}?)'/
      data descriptions(361:370) /
     1    'Poloidal current due to Reynolds stress of kt-model (A)',
     2    'Radial current due to RS of kt-model (A)',
     3    'Convective poloidal fluid neutral flux (s^{-1})',
     4    'Convective radial fluid neutral flux (s^{-1})',
     5    'Conductive poloidal fluid neutral flux (s^{-1})',
     6    'Conductive radial fluid neutral flux (s^{-1})',
     7    'Poloidal E\mU\dB turbulent energy flux (W)',
     8    'Radial E\mU\dB turbulent energy flux (W)',
     9    'Poloidal E\mU\dB turbulent enstrophy flux (s^{-3}?)',
     *    'Radial E\mU\dB turbulent enstrophy flux (s^{-3}?)'/
      data descriptions(371:380) /
     1    'Fluid neutral heat source (W)',
     2    'E\mU\dB turbulent energy source (W)',
     3    'E\mU\dB turbulent enstrophy source (s^{-3}?)',
     4    'RESKT',
     5    'RESZT',
     6    'CORKT',
     7    'CORZT',
     8    'RESEN',
     9    'CORTN',
     *    '\Gv\R_{n}^{0} (m^{2}.s^{-1})'/
      data descriptions(381:390) /
     1    'E\mU\dB turbulent energy diffusivity (m^{2}.s^{-1})',
     2    'E\mU\dB turbulent enstrophy diffusivity (m^{2}.s^{-1})',
     3    '\mtD\dfhn (W)',
     4    '\mtD\dfkt (W)',
     5    '\mtD\dfzt (?)',
     6    'Boundary fluid neutral heat source (W)',
     7    'Boundary E\mU\dB turbulent energy source (W)',
     8    'Boundary E\mU\dB turbulent enstrophy source (s^{-3}?)',
     9    'Recycling fluid neutral heat source (W)',
     *    'Recycling E\mU\dB turbulent energy source (W)'/
      data descriptions(391:400) /
     1    'Recycling E\mU\dB turbulent enstrophy source (s^{-3}?)',
     2    'tn at previous time step (eV)',
     3    'kt at previous time step (eV)',
     4    'zt at previous time step (s^{-2}?)',
     5    'Poloidal fluid neutral particle flux (s^{-1})',
     6    'Radial fluid neutral particle flux (s^{-1})',
     7    'Poloidal fluid neutral energy flux (W)',
     8    'Radial fluid neutral energy flux (W)',
     9    'Flux tube number',
     *    'iclt'/
      data descriptions(401:410) /
     1    'icle',
     2    'iceq',
     3    'icne',
     4    'icge',
     5    'icgt',
     6    'ifeq',
     7    'iveq',
     8    'ic',
     9    'Inner midplane cells',
     *    'Outer midplane cells'/
      data descriptions(411:416) /
     1    'Cell label',
     2    'Flux tube label',
     3    'Boundary cells',
     4    'Neutral pressure cells',
     5    'Electron collision number',
     6    'Main ion collision number'/
      data descriptions(417:429) /
     1    'Mass density (kg.m^{-3})',
     2    '\Gx\R_{pe} (rad/s)',
     3    '\Gx\R_{ce} (rad/s)',
     4    '\Gx\R_{ci} (rad/s)',
     5    'v_{th,e} (m/s)',
     6    'v_{th,i} (m/s)',
     7    'v_{Alfven} (m/s)',
     8    'Pol comp of fchvispar (A)',
     9    'Rad comp of fchvispar (A)',
     *    'Pol comp of fchvisper (A)',
     1    'Rad comp of fchvisper (A)',
     2    'Pol comp of fchin (A)',
     3    'Rad comp of fchin (A)'/
      data descriptions(430:439) /
     1    'Poloidal parallel particle flux (s^{-1})',
     2    'Radial parallel particle flux (s^{-1})',
     3    'Poloidal pinch particle flux (s^{-1})',
     4    'Radial pinch particle flux (s^{-1})',
     5    'Poloidal ExB drift particle flux (s^{-1})',
     6    'Radial ExB drift particle flux (s^{-1})',
     7    'Poloidal grad-B drift particle flux (s^{-1})',
     8    'Radial grad-B drift particle flux (s^{-1})',
     9    'Poloidal particle flux carried by currents (s^{-1})',
     *    'Radial particle flux carried by currents (s^{-1})'/
      data descriptions(440:449) /
     1    'Poloidal density diffusion particle flux (s^{-1})',
     2    'Radial density diffusion particle flux (s^{-1})',
     3    'Poloidal pressure diffusion particle flux (s^{-1})',
     4    'Radial pressure diffusion particle flux (s^{-1})',
     5    'Poloidal convected momentum flux (N)',
     6    'Radial convected momentum flux (N)',
     7    'Poloidal viscous momentum flux (N)',
     8    'Radial viscous momentum flux (N)',
     9    'Poloidal hybrid correction of momentum flux (N)',
     *    'Radial hybrid correction of momentum flux (N)'/
      data descriptions(450:459) /
     1    'Poloidal convective electron heat flux (W)',
     2    'Radial convective electron heat flux (W)',
     3    'Poloidal conductive electron heat flux (W)',
     4    'Radial conductive electron heat flux (W)',
     5    'Poloidal thermoelectric electron heat flux (W)',
     6    'Radial thermoelectric electron heat flux (W)',
     7    'Poloidal diamagnetic electron heat flux (W)',
     8    'Radial diamagnetic electron heat flux (W)',
     9    'Poloidal anomalous convective el. heat flux (W)',
     *    'Radial anomalous convective el. heat flux (W)'/
      data descriptions(460:469) /
     1    'Poloidal convective ion heat flux (W)',
     2    'Radial convective ion heat flux (W)',
     3    'Poloidal conductive ion heat flux (W)',
     4    'Radial conductive ion heat flux (W)',
     5    'Poloidal diamagnetic ion heat flux (W)',
     6    'Radial diamagnetic ion heat flux (W)',
     7    'Poloidal anomalous convective ion heat flux (W)',
     8    'Radial anomalous convective ion heat flux (W)',
     9    'Poloidal ion heat flux by inertia current (W)',
     *    'Radial ion heat flux by inertia current (W)'/
      data descriptions(470:479) /
     1    'Poloidal ion heat flux by par. viscosity current (W)',
     2    'Radial ion heat flux by par. viscosity current (W)',
     3    'Poloidal ion heat flux by perp. viscosity current (W)',
     4    'Radial ion heat flux by perp. viscosity current (W)',
     5    'Poloidal ion heat flux by q viscosity current (W)',
     6    'Radial ion heat flux by q viscosity current (W)',
     7    'Poloidal ion heat flux by anomalous current (W)',
     8    'Radial ion heat flux by anomalous current (W)',
     9    'Poloidal ion heat flux by kt-model current (W)',
     *    'Radial ion heat flux by kt-model current (W)'/
      data descriptions(480:489) /
     1    'Poloidal Zhdanov viscous ion heat flux (W)',
     2    'Radial Zhdanov viscous ion heat flux (W)',
     3    'Eirene particle source, atoms (s^{-1})',
     4    'Eirene particle source, molecules (s^{-1})',
     5    'Eirene particle source, test ions (s^{-1})',
     6    'Eirene particle source, recombination (s^{-1})',
     7    'Eirene particle source, core (s^{-1})',
     8    'Eirene momentum source, atoms (N)',
     9    'Eirene momentum source, molecules (N)',
     *    'Eirene momentum source, test ions (N)'/
      data descriptions(490:499) /
     1    'Eirene momentum source, recombination (N)',
     2    'Eirene electron energy source, atoms (W)',
     3    'Eirene electron energy source, molecules (W)',
     4    'Eirene electron energy source, test ions (W)',
     5    'Eirene electron energy source, recomb. (W)',
     6    'Eirene ion energy source, atoms (W)',
     7    'Eirene ion energy source, molecules (W)',
     8    'Eirene ion energy source, test ions (W)',
     9    'Eirene ion energy source, recombination (W)',
     *    'Electron-ion equipartition power (W)'/
      data descriptions(500:501) /
     1    'pol comp of the total el diamag vel [wedia.x] (m.s^{-1})',
     2    'rad comp of the total el diamag vel [wedia.y] (m.s^{-1})'/
      data descriptions(502:503) /
     1    'Poloidal pressure work energy flux (W)',
     2    'Radial pressure work energy flux (W)'/
      data descriptions(504:507) /
     1    'Poloidal diamagnetic current (A)',
     2    'Radial diamagnetic current (A)',
     3    'Poloidal anomalous current (A)',
     4    'Radial anomalous current (A)'/
      data descriptions(508:509) /
     1    'Ionisation energy (W)',
     2    'Recombination energy (W)'/
      data descriptions(510:510) /
     1    'Power loss due to recombination radiation (W)'/
      data descriptions(511:515) /
     1    'Parallel electron heat diffusivity (m^{2}.s^{-1})',
     2    'Parallel ion heat diffusivity (m^{2}.s^{-1})',
     3    'Parallel electrical conductivity (mho.m^{-1})',
     4    'Parallel thermo-electric coefficient (A.m^{-1}.eV^{-1})',
     5    'Parallel viscosity (m^{2}.s^{-1})'/
      data descriptions(516:519) /
     1    'Electron collision time (electron-ion) (s)',
     2    'Ion collision time (ion-ion) (s)',
     3    'Electron-ion temperature equilibration time (s)',
     4    'Normalized collisionality from the collision times'/
      data descriptions(520:521) /
     1    'Collision to gyro-frequency ratio from the collision times',
     2    'Radial to parallel dynamics ratio from the collision times'/
      data descriptions(522:525) /
     1    '\Gx\R_{pi} (rad/s)',
     2    'Debye length (m)',
     3    'Electron plasma beta',
     4    'Plasma beta'/
      data descriptions(526:526) /
     1    'Bremsstrahlung per ion as Eirene computes it (W)'/
      data dimensions(1:50) /
     1    1,      1,      1,      1,      1,
     2    2,      2,      2,      2,      2,
     3    1,      1,      1,      1,      1,
     4    1,      1,      1,      1,      1,
     5    1,      2,      2,      2,      2,
     6    1,      2,      2,      2,      2,
     7    2,      1,      1,      1,      1,
     8    1,      1,      1,      1,      2,
     9    2,      2,      2,      1,      1,
     *    1,      1,      2,      2,      1/
      data dimensions(51:100) /
     1    1,      1,      1,      1,      1,
     2    1,      0,      0,      1,      1,
     3    1,      1,      2,      2,      1,
     4    1,      2,      2,      2,      2,
     5    2,      2,      2,      2,      2,
     6    2,      2,      1,      1,      2,
     7    2,      2,      2,      2,      2,
     8    2,      2,      2,      2,      2,
     9    2,      2,      2,      2,      2,
     *    2,      1,      1,      1,      2/
      data dimensions(101:150) /
     1    1,      1,      2,      1,      2,
     2    2,      2,      2,      2,      2,
     3    0,      1,      2,      2,      2,
     4    2,      2,      2,      2,      1,
     5    1,      1,      1,      2,      2,
     6    1,      1,      1,      1,      1,
     7    1,      1,      1,      1,      1,
     8    2,      2,      2,      1,      1,
     9    1,      2,      2,      1,      1,
     *    1,      2,      2,      2,      0/
      data dimensions(151:200) /
     1    1,      1,      1,      1,      2,
     2    2,      2,      2,      2,      2,
     3    2,      2,      1,      1,      0,
     4    1,      1,      1,      1,      0,
     5    0,      0,      0,      0,      0,
     6    0,      0,      1,      1,      2,
     7    2,      2,      2,      1,      1,
     8    1,      2,      2,      1,      1,
     9    1,      1,      1,      1,      1,
     *    1,      1,      1,      1,      2/
      data dimensions(201:250) /
     1    1,      1,      1,      0,      2,
     2    2,      2,      2,      1,      1,
     3    1,      1,      1,      1,      1,
     4    1,      1,      1,      1,      1,
     5    2,      2,      1,      1,      1,
     6    2,      1,      1,      1,      2,
     7    2,      2,      2,      2,      2,
     8    1,      1,      1,      1,      1,
     9    1,      1,      1,      0,      1,
     *    1,      2,      0,      0,      2/
      data dimensions(251:300) /
     1    1,      1,      1,      1,      1,
     2    1,      1,      2,      2,      2,
     3    2,      2,      2,      2,      2,
     4    2,      2,      2,      2,      2,
     5    2,      2,      2,      2,      2,
     6    2,      2,      1,      2,      2,
     7    2,      2,      2,      2,      2,
     8    1,      2,      1,      2,      1,
     9    1,      1,      2,      2,      1,
     *    2,      1,      2,      2,      2/
      data dimensions(301:350) /
     1    2,      2,      1,      2,      1,
     2    1,      1,      1,      2,      2,
     3    2,      2,      2,      1,      1,
     4    1,      1,      1,      1,      1,
     5    1,      2,      2,      2,      2,
     6    2,      2,      1,      1,      1,
     7    1,      1,      1,      1,      1,
     8    1,      1,      2,      2,      1,
     9    1,      1,      1,      1,      1,
     *    1,      1,      1,      1,      2/
      data dimensions(351:400) /
     1    1,      1,      1,      1,      1,
     2    2,      2,      1,      1,      1,
     3    1,      1,      1,      1,      1,
     4    1,      1,      1,      1,      1,
     5    1,      1,      1,      1,      1,
     6    1,      1,      1,      1,      1,
     7    1,      1,      1,      1,      1,
     8    1,      1,      1,      1,      1,
     9    1,      1,      1,      1,      1,
     *    1,      1,      1,      1,      1/
      data dimensions(401:416) /
     1    1,      1,      1,      1,      1,
     2    1,      1,      1,      1,      1,
     3    1,      1,      1,      1,      1,
     4    1/
      data dimensions(417:429) /
     1    2,      1,      1,      2,      1,
     2    2,      2,      1,      1,      1,
     3    1,      1,      1/
      data dimensions(430:479) /
     1    2,      2,      2,      2,      2,
     2    2,      2,      2,      2,      2,
     3    2,      2,      2,      2,      2,
     4    2,      2,      2,      2,      2,
     5    1,      1,      1,      1,      1,
     6    1,      1,      1,      1,      1,
     7    1,      1,      1,      1,      1,
     8    1,      1,      1,      1,      1,
     9    1,      1,      1,      1,      1,
     *    1,      1,      1,      1,      1/
      data dimensions(480:499) /
     1    1,      1,      2,      2,      2,
     2    2,      2,      2,      2,      2,
     3    2,      1,      1,      1,      1,
     4    1,      1,      1,      1,      1/
      data dimensions(500:501) /
     1    1,      1/
      data dimensions(502:503) /
     1    1,      1/
      data dimensions(504:507) /
     1    1,      1,      1,      1/
      data dimensions(508:509) /
     1    2,      2/
      data dimensions(510:510) /
     1    2/
      data dimensions(511:515) /
     1    1,      1,      1,      1,      2/
      data dimensions(516:519) /
     1    1,      2,      1,      2/
      data dimensions(520:521) /
     1    2,      2/
      data dimensions(522:525) /
     1    2,      1,      1,      1/
      data dimensions(526:526) / 2 /
      data fns(1:50) /
     1 'sumx', 'sumy', 'f.x' , 'f.y' , 'intx',
     2 'inty', 'f.lx', 'f.ly', 'cont', 'surf',
     3 'line', 'both', 'phys', 'comp', 'mesh',
     4 'page', 'logf', 'linf', 'logx', 'linx',
     5 'psx' , 'psy' , 'abs' , 'clvs', 'clvd',
     6 'clvn', 'eclv', 'fclv', 'font', 'lacl',
     7 'lhor', 'lbon', 'lbof', 'lwid', 'grid',
     8 'clvl', 'sumz', 'spln', 'arow', 'arww',
     9 'pvol', 'sep' , 'vesl', 'nocp', 'sepw',
     * 'pne' , 'sq'  , 'a4p' , 'a4l' , 'same'/
      data fns(51:100) /
     1 'filo', 'spec', 'writ', 'm+'  , 'm-'  ,
     2 'm*'  , 'm/'  , 'rm+' , 'rm*' , 'rm**',
     3 'drop', 'dup' , 'swap', 'over', 'r+'  ,
     4 'r-'  , 'r*'  , 'r/'  , 'r**' , 'xsel',
     5 'ysel', 'zsel', 'mmin', 'mmax', 'rmmi',
     6 'rmma', 'new' , 'user', 'log' , 'ln'  ,
     7 'lbsz', 'ndec', 'zrng', 'aspc', 'chs' ,
     8 'sqrt', 'exp' , 'col' , 'bw'  , 'zero',
     9 'bala', 'outl', 'stdl', 'mvsk', 'ave' ,
     * 'traj', 't_#p', 'reso', 'coro', 'cora'/
      data fns(101:150) /
     1 'coni', 'shco', 'swid', 'xyrz', 't_r+',
     2 't_r-', 'mcol', 'scol', 'vcol', 'ocol',
     3 'rigz', 'noax', 'nspe', 'stow', 'xtow',
     4 'ytow', 'part', 'lbsa', 'nese', 'tese',
     5 'dase', 'ytra', 'ecol', 'uuse', 'vvse',
     6 'arox', 'aroy', 'pos' , 'ddx' , 'ddy' ,
     7 'f30' , 'f31' , 'eirc', 'debu', 'scat',
     8 'sdrop','sdup','idrop', 'idup','rdrop',
     9 'rdup', 'logt', 'lint','movie', 'omp' ,
     * 'imp' , 'yref', 'mmid','target','trgoff'/
      data fns(151:200) /
     1 'mlt'  , 'mle'  , 'meq'  , 'mne'    , 'mgt'   ,
     2 'mge'  , 'clvp' , 'xpol' , 'xpar'   , 'i+'    ,
     3 'i-'   , 'i*'   , 'i/'   , 'i**'    , 'rswap' ,
     4 'rover', 'iswap', 'iover', 'zcol'   , 'sswap' ,
     5 'sover', 'itor' , 'itom' , 'itow'   , 'itot'  ,
     6 'rtom' , 'rtow' , 'rtot' , 'itostr' , 'rtostr',
     7 'owid' , 'vwid' , 'ewid' , 'iprt'   , 'rprt'  ,
     8 'sprt' , 'list' , 'acol' , 'dcol'   , 'wcol'  ,
     9 'tcol' , 'lfsz' , 'zwid' , 'psxperp', 'expl'  ,
     * 'exps' , 'mdims', 'itoe' , 'rtoe'   , 'stoe'  /
      data fns(201:242) /
     1 'trigmesh', 'earox', 'earoy', 'earow', 'nice' ,
     2 'glsz' , 'mpsi' , 'fpsi' , 'rpsi'   , 'etal'  ,
     3 'fcol' , 'bold' , 'rmaj' , 'f.imp'  , 'f.omp' ,
     4 'f.t'  , 'sumft', 't_xy' , 'icse'   , 'fteq'  ,
     5 'sync' , 'help' , 'dflt' , 'guigeom', 'guifield',
     6 'guiefld', 'guivect', 'guievect', 'guiclv', 'guieclv',
     7 'guimvinf', 'mvframe', 'mvframev', 'mvfrstd', 'guiwfld',
     8 'samju', 'npec', 'chmf', 'mvfrstep',
     9 'guifgeom', 'guiface', 'guitface' /
      data wlabels(1:97) /
     1 'wallarea', 'ei'      , 'wallflux', 'wallhflx', 'r1'      ,
     2 'r2'      , 'z1'      , 'z2'      , 'walltemp', 'plathick',
     3 'cooltemp', 'vaprtemp', 'north'   , 'south'   , 'west'    ,
     4 'east'    , 'nseg'    , 'iwlt'    , 'iweq'    , 'iwgt'    ,
     5 'iswlt'   , 'isweq'   , 'iswgt'   , 'ibnd'    , 'walldist',
     6 'wallngth', 'sput'    , 'sput2'   , 'sputchem', 'thermev' ,
     7 'sputres' , 'backscat', 'backscae', 'erosion' , 'deposit' ,
     8 'ero_ml'  , 'depo_ml' , 'time'    , 'imapx'   , 'imapy'   ,
     9 'kappa_a' , 'kappa_b' , 'kappa_a1', 'kappa_a2', 'kappa_a3',
     * 'kappa_a4', 'kappapa1', 'kappapa2', 'kappapa3', 'kappapa4',
     1 'tgdns'   , 'cp_b1'   , 'cp_b2'   , 'cp_b3'   , 'erel'    ,
     2 'bbdyemis', 'vapprs_a', 'vapprs_b', 'vapprs'  , 'qevap'   ,
     3 'qrad'    , 'stckcoef', 'sublheat', 'ckappa_a', 'ckappa_b',
     4 'ckappaa1', 'ckappaa2', 'ckappaa3', 'ckappaa4', 'ckapppa1',
     5 'ckapppa2', 'ckapppa3', 'ckapppa4', 'ctgdns'  , 'c_cp_b1' ,
     6 'c_cp_b2' , 'c_cp_b3' , 'coathick', 'lkappa'  , 'lrho'    ,
     7 'lcp'     , 'lemis'   , 'sputfrac', 'lthick'  , 'ldepth'  ,
     8 'iwle'    , 'iwge'    , 'iswle'   , 'iswge'   , 'c_cp_b4' ,
     9 'cp_b4'   , 'kappa_a5', 'kappapa5', 'ckappaa5', 'ckapppa5',
     * 'iwne'    , 'iswne'   /
      data wdimensions(1:97) /
     1 1,       2,      2,      1,      1,
     2 1,       1,      1,      1,      1,
     3 1,       1,      1,      1,      1,
     4 1,       1,      1,      1,      1,
     5 2,       2,      2,      1,      1,
     6 1,       2,      2,      2,      1,
     7 2,       2,      2,      2,      2,
     8 2,       2,      1,      1,      1,
     9 1,       1,      1,      1,      1,
     * 1,       1,      1,      1,      1,
     1 1,       1,      1,      1,      1,
     2 1,       1,      1,      1,      1,
     3 1,       1,      1,      1,      1,
     4 1,       1,      1,      1,      1,
     5 1,       1,      1,      1,      1,
     6 1,       1,      1,      1,      1,
     7 1,       1,      2,      1,      1,
     8 1,       1,      2,      2,      1,
     9 1,       1,      1,      1,      1,
     * 1,       2/
      data wdescriptions(1:10) /
     1 'Wall area (m^{2})',
     2 'Incident energy (eV)',
     3 'Wall particle flux (m^{-2}.s^{-1})',
     4 'Wall total energy flux (W.m^{-2})',
     5 'Wall start R position (m)',
     6 'Wall end R position (m)',
     7 'Wall start Z position (m)',
     8 'Wall end Z position (m)',
     9 'Wall surface temperature (K)',
     * 'Plate thickness (m)'/
      data wdescriptions(11:20) /
     1 'Backplate temperature (K)',
     2 'Vaporisation temperature (K)',
     3 'North boundary',
     4 'South boundary',
     5 'West boundary',
     6 'East boundary',
     7 'Wall segment',
     8 'iwlt',
     9 'iweq',
     * 'iwgt'/
      data wdescriptions(21:30) /
     1 'iswlt',
     2 'isweq',
     3 'iswgt',
     4 'ibnd',
     5 'Distance along wall (m)',
     6 'Wall length (m)',
     7 'Physical sputtering yield',
     8 'Physical sputtering energy yield',
     9 'Chemical sputtering yield',
     * 'Thermal Evaporation Fluxes (/m^{2}/s)'/
      data wdescriptions(31:40) /
     1 'RES sputtering yield',
     2 'Backscattering fraction',
     3 'Backscattering energy fraction',
     4 'Gross erosion',
     5 'Gross deposition',
     6 'Monolayer erosion',
     7 'Monolayer deposition',
     8 'Plate time (s)',
     9 'imapx',
     * 'imapy'/
      data wdescriptions(41:50) /
     1 'Kappa A factor (1/AT+B) (m/W)',
     2 'Kappa B factor (1/AT+B) (m.K/W)',
     3 'Kappa A1 polynomial factor (W/m/K)',
     4 'Kappa A2 polynomial factor (W/m/K^{2})',
     5 'Kappa A3 polynomial factor (W/m/K^{3})',
     6 'Kappa A4 polynomial factor (W/m/K^{4})',
     7 'Kappa_perp A1 polynomial factor (W/m/K)',
     8 'Kappa_perp A2 polynomial factor (W/m/K^{2})',
     9 'Kappa_perp A3 polynomial factor (W/m/K^{3})',
     * 'Kappa_perp A4 polynomial factor (W/m/K^{4})'/
      data wdescriptions(51:60) /
     1 'Bulk mass density (kg/m^{3})',
     2 'Heat capacity B1 factor (J/kg/K)',
     3 'Heat capacity B2 factor (J/kg/K^{2})',
     4 'Heat capacity B3 factor',
     5 'Chemical sputtering factor erel',
     6 'Blackbody emissivity',
     7 'Vapor pressure A factor (K)',
     8 'Vapor pressure B factor',
     9 'Vapor pressure (Pa)',
     * 'Energy lost by vaporisation (J/m^{2}/s)'/
      data wdescriptions(61:80) /
     1 'Energy lost by blackbody radiation (J/m^{2}/s)',
     2 'Sticking coefficient',
     3 'Heat of sublimation (J/kg)',
     4 'Coating Kappa A factor (1/AT+B) (m/W)',
     5 'Coating Kappa B factor (1/AT+B) (m.K/W)',
     6 'Coating Kappa A1 polynomial factor (W/m/K)',
     7 'Coating Kappa A2 polynomial factor (W/m/K^{2})',
     8 'Coating Kappa A3 polynomial factor (W/m/K^{3})',
     9 'Coating Kappa A4 polynomial factor (W/m/K^{4})',
     * 'Coating Kappa_perp A1 polynomial factor (W/m/K)',
     1 'Coating Kappa_perp A2 polynomial factor (W/m/K^{2})',
     2 'Coating Kappa_perp A3 polynomial factor (W/m/K^{3})',
     3 'Coating Kappa_perp A4 polynomial factor (W/m/K^{4})',
     4 'Coating mass density (kg/m^{3})',
     5 'Coating heat capacity B1 factor (J/kg/K)',
     6 'Coating heat capacity B2 factor (J/kg/K^{2})',
     7 'Coating heat capacity B3 factor',
     8 'Coating thickness (m)',
     9 'Layer heat conductivity (W/m/K)',
     * 'Layer mass density (kg/m^{3})'/
      data wdescriptions(81:90) /
     1 'Layer heat capacity (J/kg/K)',
     2 'Layer blackbody emissivity',
     3 'Layer fraction',
     4 'Layer thickness (m)',
     5 'Layer depth (m)',
     6 'iwle',
     7 'iwge',
     8 'iswle',
     9 'iswge',
     * 'Coating heat capacity B4 factor (J/kg/K^{4})'/
      data wdescriptions(91:97) /
     1 'Bulk heat capacity B4 factor (J/kg/K^{4})',
     2 'Bulk Kappa A5 polynomial factor (W/m/K^{5})',
     3 'Bulk Kappa_perp A5 polynomial factor (W/m/K^{5})',
     4 'Coating Kappa A5 polynomial factor (W/m/K^{5})',
     5 'Coating Kappa_perp A5 polynomial factor (W/m/K^{5})',
     6 'iwne',
     7 'iswne'/
      data wlabels(98:110) /
     1 'wallfne' , 'wallfmo' , 'wallfhe' , 'wallfhi' , 'wallfhn' ,
     2 'wallfhj' , 'wallfhp' , 'wallfhm' , 'wallfnt' , 'wallfkt' ,
     3 'wallfch' , 'wallrad' , 'impdepth' /
      data wdescriptions(98:110) /
     1 'Wall electron flux (m^{-2}.s^{-1})',
     2 'Wall flux of parallel momentum (N.m^{-2})',
     3 'Wall electron energy flux (W.m^{-2})',
     4 'Wall ion energy flux (W.m^{-2})',
     5 'Wall fluid neutral energy flux (W.m^{-2})',
     6 'Wall electrostatic energy flux (W.m^{-2})',
     7 'Wall potential energy flux (W.m^{-2})',
     8 'Wall parallel kinetic energy flux (W.m^{-2})',
     9 'Wall pressure work energy flux (W.m^{-2})',
     * 'Wall E\mU\dB turbulent energy flux (W.m^{-2})',
     1 'Wall current density (A.m^{-2})',
     2 'Wall radiation load (W.m^{-2})',
     3 'Mean implantation depth (m)'/
      data wdimensions(98:110) /
     1 1,       2,      1,      1,      1,
     2 1,       2,      2,      1,      1,
     3 1,       1,      2/
      data wlabels(111:126) /
     1 'wldna'   , 'wldnm'   , 'wldra'   , 'wldrm'   , 'ewlda'   ,
     2 'ewldm'   , 'ewldea'  , 'ewldem'  , 'ewldt'   , 'wldpa'   ,
     3 'wldpm'   , 'ewldrp'  , 'wldspta' , 'wldsptm' , 'wlpump'  ,
     4 'walldep' /
      data wdescriptions(111:126) /
     1 'Incident atom flux (m^{-2}.s^{-1})',
     2 'Incident molecule flux (m^{-2}.s^{-1})',
     3 'Backscattered atom flux (m^{-2}.s^{-1})',
     4 'Backscattered molecule flux (m^{-2}.s^{-1})',
     5 'Incident atom energy flux (W.m^{-2})',
     6 'Incident molecule energy flux (W.m^{-2})',
     7 'Energy re-emitted by backscattered atoms (W.m^{-2})',
     8 'Energy re-emitted by backscattered molecules (W.m^{-2})',
     9 'Net neutral energy load (W.m^{-2})',
     * 'Atoms from backscattered and re-emitted ions (m^{-2}.s^{-1})',
     1 'Molecules from backscattered, re-emitted ions (m^{-2}.s^{-1})',
     2 'Energy from backscattered and re-emitted ions (W.m^{-2})',
     3 'Sputtered atoms (m^{-2}.s^{-1})',
     4 'Sputtered molecules (m^{-2}.s^{-1})',
     5 'Pumped flux (m^{-2}.s^{-1})',
     6 'Net deposited energy flux (W.m^{-2})'/
      data wdimensions(111:126) /
     1 2,       2,      2,      2,      2,
     2 2,       2,      2,      1,      2,
     3 2,       1,      2,      2,      2,
     4 1/
      data wlabels(127:161) /
     1 'wnapll'  , 'wnananm' , 'wnapanm' , 'wnapnch' , 'wnaecrb' ,
     2 'wnadia'  , 'wnach'   , 'wmoflua' , 'wmocvsa' , 'wmohybr' ,
     3 'wheconv' , 'whecond' , 'whethj'  , 'whedia'  , 'whestr' ,
     4 'whiconv' , 'whicond' , 'whidia'  , 'whistr'  , 'whiinrt' ,
     5 'whivspa' , 'whivspe' , 'whivisq' , 'whianml' , 'whivskt' ,
     6 'whivzh'  , 'wchp'    , 'wchdia'  , 'wchanml' , 'wchinrt' ,
     7 'wchvspa' , 'wchvspe' , 'wchvisq' , 'wchvskt' , 'wchn' /
      data wdescriptions(127:161) /
     1 'Wall parallel particle flux (m^{-2}.s^{-1})',
     2 'Wall density diffusion particle flux (m^{-2}.s^{-1})',
     3 'Wall pressure diffusion particle flux (m^{-2}.s^{-1})',
     4 'Wall pinch particle flux (m^{-2}.s^{-1})',
     5 'Wall ExB drift particle flux (m^{-2}.s^{-1})',
     6 'Wall grad-B drift particle flux (m^{-2}.s^{-1})',
     7 'Wall particle flux carried by currents (m^{-2}.s^{-1})',
     8 'Wall convected momentum flux (N.m^{-2})',
     9 'Wall viscous momentum flux (N.m^{-2})',
     * 'Wall hybrid correction of momentum flux (N.m^{-2})',
     1 'Wall convective electron heat flux (W.m^{-2})',
     2 'Wall conductive electron heat flux (W.m^{-2})',
     3 'Wall thermoelectric electron heat flux (W.m^{-2})',
     4 'Wall diamagnetic electron heat flux (W.m^{-2})',
     5 'Wall anomalous convective el. heat flux (W.m^{-2})',
     6 'Wall convective ion heat flux (W.m^{-2})',
     7 'Wall conductive ion heat flux (W.m^{-2})',
     8 'Wall diamagnetic ion heat flux (W.m^{-2})',
     9 'Wall anomalous convective ion heat flux (W.m^{-2})',
     * 'Wall ion heat flux by inertia current (W.m^{-2})',
     1 'Wall ion heat flux by par. visc. current (W.m^{-2})',
     2 'Wall ion heat flux by perp. visc. current (W.m^{-2})',
     3 'Wall ion heat flux by q visc. current (W.m^{-2})',
     4 'Wall ion heat flux by anomalous current (W.m^{-2})',
     5 'Wall ion heat flux by kt-model current (W.m^{-2})',
     6 'Wall Zhdanov viscous ion heat flux (W.m^{-2})',
     7 'Wall parallel current, poloidal part (A.m^{-2})',
     8 'Wall diamagnetic current (A.m^{-2})',
     9 'Wall anomalous current (A.m^{-2})',
     * 'Wall inertia and gyroviscosity current (A.m^{-2})',
     1 'Wall parallel viscosity current (A.m^{-2})',
     2 'Wall perpendicular viscosity current (A.m^{-2})',
     3 'Wall heat flux viscosity current (A.m^{-2})',
     4 'Wall kt-model Reynolds stress current (A.m^{-2})',
     5 'Wall current of the neutrals (A.m^{-2})'/
      data wdimensions(127:161) /
     1 2,       2,       2,       2,       2,
     2 2,       2,       2,       2,       2,
     3 1,       1,       1,       1,       1,
     4 1,       1,       1,       1,       1,
     5 1,       1,       1,       1,       1,
     6 1,       1,       1,       1,       1,
     7 1,       1,       1,       1,       1/
      data wlabels(162:162) / 'wstrat' /
      data wdescriptions(162:162) /
     1 'The next EIRENE wall quantity of one stratum only'/
      data wdimensions(162:162) / 1 /
      data wlabels(163:164) / 'ewldk', 'ewldp' /
      data wdescriptions(163:164) /
     1 'Net kinetic energy load of the neutrals (W.m^{-2})',
     2 'Potential energy of molecules formed at the wall (W.m^{-2})'/
      data wdimensions(163:164) / 1, 1 /
      data wlabels(165:165) / 'ewsurf' /
      data wdescriptions(165:165) /
     1 'Eirene surface of the element'/
      data wdimensions(165:165) / 1 /
      data wlabels(166:169) / 'wradel', 'wradsrc', 'wradreg', 'wrad3d' /
      data wdescriptions(166:169) /
     1 'Wall radiation load by element (W.m^{-2})',
     2 'Wall radiation load by source (W.m^{-2})',
     3 'Wall radiation load by emitting region (W.m^{-2})',
     4 'Wall load of the radiation density on the stack (W.m^{-2})'/
      data wdimensions(166:169) / 2, 2, 2, 2 /
      data wlabels(170:186) /
     1 'wthload', 'wthlpl', 'wthlrad', 'wthlneu', 'wthclass',
     2 'wthsurf', 'wthmean', 'wthir', 'wthirmn',
     3 'wthdir', 'wthupk', 'wthsect', 'wthtor', 'wthirtor',
     4 'wthhist', 'wthparts', 'wthemis' /
      data wdescriptions(170:186) /
     1 'Heat load of the wall elements (W.m^{-2})',
     2 'Plasma heat load (W.m^{-2})',
     3 'Radiation heat load (W.m^{-2})',
     4 'Neutrals heat load (W.m^{-2})',
     5 'Wall heat class of the element',
     6 'Surface temperature, hottest point (K)',
     7 'Surface temperature, mean over the tile (K)',
     8 'IR radiance, hottest point (W.m^{-2}.sr^{-1})',
     9 'IR radiance, mean over the tile (W.m^{-2}.sr^{-1})',
     * 'Toroidal direction of the tiles',
     1 'Position of the hottest point along the tile',
     2 'Tile sectors',
     3 'Surface temperature along the tile (K)',
     4 'IR radiance along the tile (W.m^{-2}.sr^{-1})',
     5 'Hottest surface temperature in time (K)',
     6 'Heat loads of the tile parts (W.m^{-2})',
     7 'Emissivity of the surface'/
      data wdimensions(170:186) /
     1 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1 /
      data efns /
     1 'edims', 'sumt' , 'esurf', 'eabs' , 'esumz',
     2 'em+'  , 'em-'  , 'em*'  , 'em/'  , 'rem+' ,
     3 'rem-' , 'rem*' , 'rem/' , 'rem**', 'edrop',
     4 'edup' , 'eswap', 'eover', 'elist', 'esel' ,
     5 'ezsel', 'emmin', 'emmax', 'remmi', 'remma',
     6 'emlt' , 'emle' , 'emeq' , 'emne' , 'emgt' ,
     7 'emge' , 'elog' , 'eln'  , 'esqrt', 'eexp' ,
     8 'ezrng', 'echs' , 'etos' , 'epos' , 'evac' ,
     9 'echor', 'echbx', 'echvl', 'echmp', 'ecam' ,
     * 'eoutp', 'eprt' , 'eavg', 'eamju', 'echmf'/
      data wfns /
     1 'wall' , 'wall_ank', 'logw' , 'linw' , 'logxw',
     2 'linxw', 'plwl'    , 'sumw' , 'intw' , 'intw*',
     3 'pswa' , 'wclvs'   , 'wclvd', 'wclvn', 'wclvp',
     4 'wwid' , 'wabs'    , 'ddw'  , 'wsumz', 'pwne' ,
     5 'wm+'  , 'wm-'     , 'wm*'  , 'wm/'  , 'rwm+' ,
     6 'rwm-' , 'rwm*'    , 'rwm/' , 'rwm**', 'wdrop',
     7 'wdup' , 'wswap'   , 'wover', 'wsel' , 'wzsel',
     8 'wmmin', 'wmmax'   , 'rwmmi', 'rwmma', 'wmlt' ,
     9 'wmle' , 'wmeq'    , 'wmne' , 'wmgt' , 'wmge' ,
     * 'wlog' , 'wln'     , 'wsqrt', 'wexp' , 'wzrng',
     1 'wchs' , 'wtos'    , 'wtot' , 'wpos' , 'wsaw' ,
     2 'wallf', 'outpw'   , 'wprt' , 'wtab' , 'wlld' ,
     3 'woff' , 'wlist'   , 'wthget', 'wthset'/
      data trgfns /
     1 'logtrg'  , 'lintrg'  , 'tclvs'   , 'tclvd'   , 'tclvn'   ,
     2 'trg.w'   , 'trg.z'   , 'sumtrgw' , 'sumtrgz' , 'inttrgw' ,
     3 'inttrgz' , 'trgddw'  , 'trgddp'  , 'trgddz'  , 'rtrgm+'  ,
     4 'rtrgm-'  , 'rtrgm*'  , 'rtrgm/'  , 'rtrgm**' , 'trgdrop' ,
     5 'trgtemp' , 'trgwsel' , 'rtrgmmi' , 'rtrgmma' , 'trglt'   ,
     6 'trgle'   , 'trgeq'   , 'trgne'   , 'trggt'   , 'trgge'   ,
     7 'trglog'  , 'trgln'   , 'trgsqrt' , 'trgexp'  , 'trgchs'  ,
     8 'trgtow'  , 'trgpos'  , 'outptrg' , 'trgprt'  , 'trgsurf' ,
     9 'kappa_ab', 'kappa'   , 'dkappadt', 'kappap'  , 'kappapdt',
     * 'cp'      , 'trgwidth', 'trgdepth', 'trgdup'  , 'trgswap' ,
     1 'trgover' , 'trgmmin' , 'trgmmax' , 'trgr1'   , 'trgr2'   ,
     2 'trgz1'   , 'trgz2'   , 'trgnorth', 'trgsouth', 'trgwest' ,
     3 'trgeast' , 'trgseg'  , 'itrglt'  , 'itrgeq'  , 'itrggt'  ,
     4 'trgm+'   , 'trgm-'   , 'trgm*'   , 'trgm/'   , 'trgvol'  ,
     5 'tclvp'   , 'inttrgw*', 'ztrglt'  , 'ztrgeq'  , 'ztrggt'  ,
     6 'trgabs'  , 'trgiz'   , 'logxtrg' , 'linxtrg' , 'trglist' ,
     7 'rho'     , 'trgtab'  , 'trgibnd' , 'itrgle'  , 'itrgge'  ,
     8 'ztrgle'  , 'ztrgge'  , 'itrgne'  , 'ztrgne'  /
      data elabels /
     1 'pdena'   , 'pdenm'   , 'pdeni'   , 'edena'   , 'edenm'   ,
     2 'edeni'   , 'vxdena'  , 'vxdenm'  , 'vxdeni'  , 'vydena'  ,
     3 'vydenm'  , 'vydeni'  , 'vzdena'  , 'vzdenm'  , 'vzdeni'  ,
     4 'triarea' , 'triavol' , 'tr'      , 'tz'      , 'tindex'  ,
     5 'vxa'     , 'vxm'     , 'vxi'     , 'vya'     , 'vym'     ,
     6 'vyi'     , 'vza'     , 'vzm'     , 'vzi'     , 'massa'   ,
     7 'massm'   , 'massi'   , 'pux'     , 'puy'     , 'pvx'     ,
     8 'pvy'     , 'tempa'   , 'tempm'   , 'tempi'   , 'presa'   ,
     9 'presm'   , 'presi'   , 'fxdena'  , 'fxdenm'  , 'fxdeni'  ,
     * 'fydena'  , 'fydenm'  , 'fydeni'  , 'fzdena'  , 'fzdenm'  ,
     1 'fzdeni'  /
      data edimensions /
     1     2, 2, 2, 2, 2,
     2     2, 2, 2, 2, 2,
     3     2, 2, 2, 2, 2,
     4     1, 1, 1, 1, 1,
     5     2, 2, 2, 2, 2,
     6     2, 2, 2, 2, 2,
     7     2, 2, 1, 1, 1,
     8     1, 2, 2, 2, 2,
     9     2, 2, 2, 2, 2,
     *     2, 2, 2, 2, 2,
     1     2/
      data edescriptions(1:10) /
     1 'Atoms particle density (m^{-3})',
     2 'Molecules particle density (m^{-3})',
     3 'Test ions particle density (m^{-3})',
     4 'Atoms energy density (eV.m^{-3})',
     5 'Molecules energy density (eV.m^{-3})',
     6 'Test ions energy density (eV.m^{-3})',
     7 'Atoms Cartesian X-momentum density (kg.m^{-2}.s^{-1})',
     8 'Molecules Cartesian X-momentum density (kg.m^{-2}.s^{-1})',
     9 'Test ions Cartesian X-momentum density (kg.m^{-2}.s^{-1})',
     * 'Atoms Cartesian Y-momentum density (kg.m^{-2}.s^{-1})'/
      data edescriptions(11:20) /
     1 'Molecules Cartesian Y-momentum density (kg.m^{-2}.s^{-1})',
     2 'Test ions Cartesian Y-momentum density (kg.m^{-2}.s^{-1})',
     3 'Atoms Cartesian Z-momentum density (kg.m^{-2}.s^{-1})',
     4 'Molecules Cartesian Z-momentum density (kg.m^{-2}.s^{-1})',
     5 'Test ions Cartesian Z-momentum density (kg.m^{-2}.s^{-1})',
     6 'Triangle area (m^{2})',
     7 'Triangle volume (m^{3})',
     8 'Triangle centroid R coordinate (m)',
     9 'Triangle centroid Z coordinate (m)',
     * 'Triangle index'/
      data edescriptions(21:30) /
     1 'Atoms Cartesian X-directed velocity (m.s^{-1})',
     2 'Molecules Cartesian X-directed velocity (m.s^{-1})',
     3 'Test ions Cartesian X-directed velocity (m.s^{-1})',
     4 'Atoms Cartesian Y-directed velocity (m.s^{-1})',
     5 'Molecules Cartesian Y-directed velocity (m.s^{-1})',
     6 'Test ions Cartesian Y-directed velocity (m.s^{-1})',
     7 'Atoms Cartesian Z-directed velocity (m.s^{-1})',
     8 'Molecules Cartesian Z-directed velocity (m.s^{-1})',
     9 'Test ions Cartesian Z-directed velocity (m.s^{-1})',
     * 'Atom mass (kg)'/
      data edescriptions(31:36) /
     1 'Molecule mass (kg)',
     2 'Molecular ion mass (kg)',
     3 'PUX',
     4 'PUY',
     5 'PVX',
     6 'PVY'/
      data edescriptions(37:51) /
     1 'Atoms temperature (eV)',
     2 'Molecules temperature (eV)',
     3 'Test ions temperature (eV)',
     4 'Atoms pressure (Pa)',
     5 'Molecules pressure (Pa)',
     6 'Test ions pressure (Pa)',
     7 'Atoms Cartesian X-particle flux density (m^{-2}.s^{-1})',
     8 'Molecules Cartesian X-particle flux density (m^{-2}.s^{-1})',
     9 'Test ions Cartesian X-particle flux density (m^{-2}.s^{-1})',
     * 'Atoms Cartesian Y-particle flux density (m^{-2}.s^{-1})',
     1 'Molecules Cartesian Y-particle flux density (m^{-2}.s^{-1})',
     2 'Test ions Cartesian Y-particle flux density (m^{-2}.s^{-1})',
     3 'Atoms Cartesian Z-particle flux density (m^{-2}.s^{-1})',
     4 'Molecules Cartesian Z-particle flux density (m^{-2}.s^{-1})',
     5 'Test ions Cartesian Z-particle flux density (m^{-2}.s^{-1})'/
      data sparameters /
     1 'extl'    , 'cltb' , 'chor', 'chpl'    , 'cmd' ,
     2 'cmdcdf'  , 'chbx' , 'chvl', 'flux'    , 'chmp',
     3 'cam'     , 'movi' , 'sonn', 'saw'     , 'oson',
     4 'uedgegrd', 'expf' , 'outp', 'pdev'    , 'mprt',
     5 'mtab'    , 'amju' , 'adas', 'wallblbl', 'trgblbl',
     6 'glbl'    , 'wlbl' , 'tlbl', 'wslbl'   , 'tranprof',
     7 'elbl'    , 'eslbl', 'xlab', 'ylab', 'csaw'/
      data constant_name /
     1 'me'    ,'mp' , 'ev'  , 'qe'   , 'mu0',
     2 'eps0'  ,'pi' , 'c'   , 'avogr', 'kbolt'/
      data constant_value /
     1  me,      mp,    ev,     qe,      mu0,
     2  eps0,    pi,    c,      avogr,   kbolt/

      end module b2mod_b2plot_help
