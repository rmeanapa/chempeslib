!> @brief Own the published Rocha--Varandas ground-state SiC2 CHIPR fit kernels.
module chempeslib_sic2_rocha_chipr_support
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate_internal

    contains

    !> @brief Evaluate the released ground-state SiC2 CHIPR fit in bohr and hartree.
    subroutine evaluate_internal( r, pot, der, dvdr )
        implicit none
        integer, parameter    :: nx = 3
        real(wp), intent(in)  :: r(nx)
        logical, intent(in)   :: der
        real(wp), intent(out) :: pot, dvdr(nx)
        real(wp)              :: sumv2, v3
        real(wp)              :: dvdr3bd(nx)
        real(wp)              :: dvdr2bd(nx)
        real(wp)              :: v2(nx)
        !###### TWO-BODY TERMS
        call chipr_c2(r(1), v2(1), der, dvdr2bd(1))
        call chipr_sic(r(2), v2(2), der, dvdr2bd(2))
        call chipr_sic(r(3), v2(3), der, dvdr2bd(3))
        !###### THREE-BODY TERM
        call chipr_triat(r, v3, der, dvdr3bd)
        sumv2 = sum(v2)
        pot   = sumv2+v3
        !###### CALCULATING ANALYTIC DERIVATIVES OF V WITH RESPECT TO R IF DER=.TRUE.
        if( der )then
            dvdr(1) = dvdr2bd(1)+dvdr3bd(1)
            dvdr(2) = dvdr2bd(2)+dvdr3bd(2)
            dvdr(3) = dvdr2bd(3)+dvdr3bd(3)
        else
            dvdr(1) = 1000
            dvdr(2) = 1000
            dvdr(3) = 1000
        endif
    end subroutine evaluate_internal

    !> @brief Evaluate chipr_triat.
    subroutine chipr_triat( r, pot, der, dvdr )
        implicit none
        character(len=3), parameter :: moltyp = "AB2"
        integer, parameter          :: deg    = 2
        integer, parameter          :: nc     = 192
        integer, parameter          :: nx     = 3
        integer                     :: i, j, k, l, m, s, o, id
        integer                     :: polorder
        integer                     :: bsorder(deg), ncbas(deg)
        real(wp)                    :: c(nc)
        real(wp), allocatable       :: pol(:), bs(:)
        real(wp)                    :: r(3)
        real(wp)                    :: pot
        integer                     :: ncpol, sumc
        real(wp)                    :: y(nx)
        integer                     :: totnum, mnum
        integer                     :: p(3,6)
        logical                     :: der
        real(wp), allocatable       :: dvdy1(:)
        real(wp), allocatable       :: dvdy2(:)
        real(wp), allocatable       :: dvdy3(:)
        real(wp)                    :: dvdr(nx), dydr(nx)
        c(   1)    = -0.12969714563085869230008029262535274e+02_wp
        c(   2)    = -0.28981795950199731315422013722127303e+01_wp
        c(   3)    = 0.33689117237020349193699075840413570e+03_wp
        c(   4)    = -0.23923435018712023492071239161305130e+02_wp
        c(   5)    = -0.46166882945884403000036400044336915e+02_wp
        c(   6)    = 0.57756479972061377736736176302656531e+02_wp
        c(   7)    = -0.21576942099504653924668673425912857e+04_wp
        c(   8)    = -0.14138525352394160563562763854861259e+04_wp
        c(   9)    = 0.34469591498602500223569222725927830e+03_wp
        c(  10)    = 0.48230910606085245717622456140816212e+03_wp
        c(  11)    = -0.26635694929253122609225101768970490e+03_wp
        c(  12)    = 0.72588229366135146847227588295936584e+03_wp
        c(  13)    = -0.62929362929144667759828735142946243e+03_wp
        c(  14)    = 0.80786413453610648502944968640804291e+04_wp
        c(  15)    = 0.12710318890795941115356981754302979e+05_wp
        c(  16)    = -0.17474914166909477444278309121727943e+04_wp
        c(  17)    = -0.23081460549319995152472984045743942e+04_wp
        c(  18)    = 0.36477893532933040887655806727707386e+03_wp
        c(  19)    = -0.30693531416049103199839009903371334e+03_wp
        c(  20)    = -0.40944789111639156544697470963001251e+04_wp
        c(  21)    = 0.36014062240722050773911178112030029e+04_wp
        c(  22)    = -0.41478697990955952263902872800827026e+04_wp
        c(  23)    = 0.31889989863718683409388177096843719e+04_wp
        c(  24)    = -0.18031483017446604208089411258697510e+05_wp
        c(  25)    = -0.37380384451874873775523155927658081e+05_wp
        c(  26)    = -0.18428327257544420717749744653701782e+05_wp
        c(  27)    = 0.48360861661926510350895114243030548e+04_wp
        c(  28)    = 0.43880029727945302511216141283512115e+04_wp
        c(  29)    = -0.16482352960380987951793940737843513e+04_wp
        c(  30)    = 0.30311656514106844042544253170490265e+04_wp
        c(  31)    = 0.12097010805878562678117305040359497e+05_wp
        c(  32)    = 0.23419269591667275562940631061792374e+04_wp
        c(  33)    = -0.37659606452571692898345645517110825e+04_wp
        c(  34)    = 0.12903453464943906510598026216030121e+05_wp
        c(  35)    = -0.16630489188998439203714951872825623e+05_wp
        c(  36)    = 0.13908527827544259707792662084102631e+05_wp
        c(  37)    = -0.91835267681798904959578067064285278e+04_wp
        c(  38)    = 0.23239796166468946466920897364616394e+05_wp
        c(  39)    = 0.71573233010358104365877807140350342e+05_wp
        c(  40)    = 0.72448442712843127083033323287963867e+05_wp
        c(  41)    = -0.62350463998854911551461555063724518e+04_wp
        c(  42)    = -0.13539385591026334623165894299745560e+04_wp
        c(  43)    = -0.82541018348307443375233560800552368e+04_wp
        c(  44)    = 0.10851018628892214110237546265125275e+05_wp
        c(  45)    = -0.12095645061870247445767745375633240e+05_wp
        c(  46)    = -0.17679207113018990639830008149147034e+05_wp
        c(  47)    = -0.84706729216137173352763056755065918e+04_wp
        c(  48)    = 0.27188255970906789116270374506711960e+04_wp
        c(  49)    = -0.25092573695933340786723420023918152e+05_wp
        c(  50)    = -0.53069289925644543473026715219020844e+04_wp
        c(  51)    = 0.18195201704759019776247441768646240e+05_wp
        c(  52)    = -0.28993272427337851695483550429344177e+05_wp
        c(  53)    = 0.38911426889141723222564905881881714e+05_wp
        c(  54)    = -0.27410943097321945970179513096809387e+05_wp
        c(  55)    = 0.16835143877931564929895102977752686e+05_wp
        c(  56)    = -0.14667579209140585589921101927757263e+05_wp
        c(  57)    = -0.84570624761878279969096183776855469e+05_wp
        c(  58)    = -0.10582538949980704637710005044937134e+06_wp
        c(  59)    = -0.38019480841803320799954235553741455e+05_wp
        c(  60)    = -0.43004787758823289323117933236062527e+03_wp
        c(  61)    = -0.36463062981009620671102311462163925e+04_wp
        c(  62)    = 0.20165577064566288754576817154884338e+05_wp
        c(  63)    = -0.24303976003420277265831828117370605e+05_wp
        c(  64)    = 0.29071412613246979162795469164848328e+05_wp
        c(  65)    = 0.28443401713577118243847507983446121e+04_wp
        c(  66)    = 0.16155906439546592082479037344455719e+05_wp
        c(  67)    = 0.13140900266189621561352396383881569e+04_wp
        c(  68)    = -0.95073649731527220865245908498764038e+04_wp
        c(  69)    = 0.43198149901326039980631321668624878e+05_wp
        c(  70)    = 0.91675278018145454552723094820976257e+04_wp
        c(  71)    = 0.12413112939177447060501435771584511e+04_wp
        c(  72)    = 0.21011627795437707391101866960525513e+05_wp
        c(  73)    = 0.85826669906830193212954327464103699e+04_wp
        c(  74)    = -0.47241790196638583438470959663391113e+05_wp
        c(  75)    = 0.49512429865101410541683435440063477e+05_wp
        c(  76)    = -0.48139534736106354102957993745803833e+05_wp
        c(  77)    = 0.30494694893889311060775071382522583e+05_wp
        c(  78)    = -0.20909240455188381019979715347290039e+05_wp
        c(  79)    = -0.11841421741405636680610768962651491e+03_wp
        c(  80)    = 0.60549448382280723308213055133819580e+05_wp
        c(  81)    = 0.94081886036286348826251924037933350e+05_wp
        c(  82)    = 0.65042167775038869876880198717117310e+05_wp
        c(  83)    = 0.10406463813437769204028882086277008e+05_wp
        c(  84)    = -0.95062297697274334495887160301208496e+03_wp
        c(  85)    = -0.45192745588637017135624773800373077e+04_wp
        c(  86)    = -0.13990277787555571194388903677463531e+05_wp
        c(  87)    = 0.28242957087484737712657079100608826e+05_wp
        c(  88)    = -0.33405727196617182926274836063385010e+05_wp
        c(  89)    = 0.14440688823173724813386797904968262e+05_wp
        c(  90)    = -0.24536994574371019552927464246749878e+05_wp
        c(  91)    = 0.69489343473134058513096533715724945e+04_wp
        c(  92)    = 0.33014591809761491276731248944997787e+04_wp
        c(  93)    = -0.23871994804718517116270959377288818e+05_wp
        c(  94)    = -0.61713540633209740917664021253585815e+04_wp
        c(  95)    = -0.11730070880119395951624028384685516e+05_wp
        c(  96)    = 0.63879919178937971082632429897785187e+04_wp
        c(  97)    = -0.38690961617184490023646503686904907e+05_wp
        c(  98)    = -0.21026054965186017398082185536623001e+04_wp
        c(  99)    = 0.11458147162152363307541236281394958e+04_wp
        c( 100)    = -0.89685016495776490046409890055656433e+04_wp
        c( 101)    = -0.80834243341020473962998948991298676e+04_wp
        c( 102)    = 0.59828170749486955173779278993606567e+05_wp
        c( 103)    = -0.54756941126497164077591150999069214e+05_wp
        c( 104)    = 0.30788968728505940816830843687057495e+05_wp
        c( 105)    = -0.17108562851355993188917636871337891e+05_wp
        c( 106)    = 0.17343277299841443891637027263641357e+05_wp
        c( 107)    = 0.59451247760415817538159899413585663e+04_wp
        c( 108)    = -0.27920541175697300786850973963737488e+05_wp
        c( 109)    = -0.31795518850800188374705612659454346e+05_wp
        c( 110)    = -0.62709413879285944858565926551818848e+05_wp
        c( 111)    = 0.43006918230203345956397242844104767e+04_wp
        c( 112)    = -0.10537950815796593815321102738380432e+05_wp
        c( 113)    = 0.76329889263091363318380899727344513e+04_wp
        c( 114)    = -0.17439478474173622089438140392303467e+05_wp
        c( 115)    = 0.35064260200356409768573939800262451e+05_wp
        c( 116)    = -0.29782156540001389657845720648765564e+05_wp
        c( 117)    = 0.15604888509798227460123598575592041e+05_wp
        c( 118)    = -0.58001115902431465656263753771781921e+04_wp
        c( 119)    = 0.12257799432721796620171517133712769e+05_wp
        c( 120)    = -0.22064493181190227915067225694656372e+05_wp
        c( 121)    = 0.13307580687962907177279703319072723e+05_wp
        c( 122)    = 0.10593331633799038172583095729351044e+05_wp
        c( 123)    = -0.15557253070290678806486539542675018e+05_wp
        c( 124)    = 0.37097076997983822366222739219665527e+05_wp
        c( 125)    = -0.87254182997749994683545082807540894e+04_wp
        c( 126)    = -0.15451105462207991877221502363681793e+05_wp
        c( 127)    = 0.32235464924631574831437319517135620e+05_wp
        c( 128)    = -0.27105771659398917108774185180664062e+05_wp
        c( 129)    = 0.18323756376054032443789765238761902e+05_wp
        c( 130)    = 0.98551544249712042073952034115791321e+04_wp
        c( 131)    = 0.91188362172716151690110564231872559e+04_wp
        c( 132)    = 0.76910730956548468384426087141036987e+04_wp
        c( 133)    = -0.11835134228113445715280249714851379e+05_wp
        c( 134)    = 0.59904424204774159079534001648426056e+04_wp
        c( 135)    = -0.11725341832495819289761129766702652e+04_wp
        c( 136)    = -0.34269624932541766611393541097640991e+05_wp
        c( 137)    = 0.34475880019666139560285955667495728e+05_wp
        c( 138)    = -0.90789072715746551693882793188095093e+04_wp
        c( 139)    = 0.27753079126397610707499552518129349e+04_wp
        c( 140)    = -0.85190814253951321006752550601959229e+04_wp
        c( 141)    = -0.26489236009005030609841924160718918e+04_wp
        c( 142)    = 0.76678326947115647271857596933841705e+04_wp
        c( 143)    = -0.16619082229652576643275097012519836e+04_wp
        c( 144)    = 0.23888817912456150224898010492324829e+05_wp
        c( 145)    = -0.25070127699477493479207623749971390e+04_wp
        c( 146)    = 0.34360449328511172097933012992143631e+04_wp
        c( 147)    = -0.42742196362735585353220812976360321e+04_wp
        c( 148)    = 0.94880049991026462521404027938842773e+04_wp
        c( 149)    = -0.10341122375799401197582483291625977e+05_wp
        c( 150)    = -0.17724873209874110671080416068434715e+04_wp
        c( 151)    = 0.81411535291338213937706314027309418e+04_wp
        c( 152)    = -0.19349410583168394168751547113060951e+04_wp
        c( 153)    = -0.95255479949448738352657528594136238e+03_wp
        c( 154)    = 0.22892112783139041312097106128931046e+04_wp
        c( 155)    = -0.45375331329889149856171570718288422e+04_wp
        c( 156)    = 0.24036310008982100043795071542263031e+04_wp
        c( 157)    = -0.59059905281999281214666552841663361e+04_wp
        c( 158)    = 0.54024971824127387662883847951889038e+04_wp
        c( 159)    = -0.12865437550008682592306286096572876e+05_wp
        c( 160)    = 0.29490610425487644533859565854072571e+05_wp
        c( 161)    = -0.19822743955630605341866612434387207e+05_wp
        c( 162)    = 0.51832528408128682713140733540058136e+04_wp
        c( 163)    = 0.58979776427868737300741486251354218e+04_wp
        c( 164)    = -0.24201887838140512030804529786109924e+05_wp
        c( 165)    = 0.91824901725568834081059321761131287e+04_wp
        c( 166)    = -0.25703312300327829689194913953542709e+04_wp
        c( 167)    = -0.11757601102590653681545518338680267e+05_wp
        c( 168)    = 0.27692185001015226589515805244445801e+05_wp
        c( 169)    = -0.14959046422159330177237279713153839e+05_wp
        c( 170)    = 0.32467898054510385463800048455595970e+03_wp
        c( 171)    = -0.10386109413093445255071856081485748e+04_wp
        c( 172)    = -0.62301352186316662482568062841892242e+04_wp
        c( 173)    = 0.39483089964708160550799220800399780e+04_wp
        c( 174)    = -0.18404918004830667541682487353682518e+04_wp
        c( 175)    = 0.33546265883954529272159561514854431e+04_wp
        c( 176)    = 0.79146865221214466146193444728851318e+04_wp
        c( 177)    = -0.98159179377882574044633656740188599e+04_wp
        c( 178)    = 0.69825496972700545939005678519606590e+03_wp
        c( 179)    = 0.86587998252548516120441490784287453e+03_wp
        c( 180)    = 0.18247095123875749322905903682112694e+04_wp
        c( 181)    = 0.27553563654330703869277385820169002e+00_wp
        c( 182)    = 0.14692623981305912820971570909023285e+05_wp
        c( 183)    = 0.75000000000000000000000000000000000e+00_wp
        c( 184)    = 0.50000000000000000000000000000000000e+00_wp
        c( 185)    = 0.15500000000000000444089209850062616e+01_wp
        c( 186)    = 0.50000000000000000000000000000000000e+00_wp
        c( 187)    = 0.32320184402610707685710167424986139e+00_wp
        c( 188)    = 0.14418523204558876386727206408977509e+05_wp
        c( 189)    = 0.75000000000000000000000000000000000e+00_wp
        c( 190)    = 0.50000000000000000000000000000000000e+00_wp
        c( 191)    = 0.35000000000000000000000000000000000e+01_wp
        c( 192)    = 0.75000000000000000000000000000000000e+00_wp
        bsorder(1) = 2
        bsorder(2) = 2
        polorder   = 11
        do i=1, deg
            ncbas(i) = 0
            ncbas(i) = 2*bsorder(i)+2
        enddo
        call polnc(polorder, moltyp, ncpol)
        allocate(pol(ncpol))
        allocate(dvdy1(ncpol), dvdy2(ncpol), dvdy3(ncpol))
        do i=1, ncpol
            pol(i)   = 0.00e+00_wp
            dvdy1(i) = 0.00e+00_wp
            dvdy2(i) = 0.00e+00_wp
            dvdy3(i) = 0.00e+00_wp
        enddo
        do i=1, nx
            y(i)    = 0.0e+00_wp
            dydr(i) = 0.0e+00_wp
            dvdr(i) = 0.0e+00_wp
        enddo
        sumc = ncpol
        do i=1, deg
            allocate(bs(ncbas(i)))
            do j=1, ncbas(i)
                bs(j) = 0.0e+00_wp
            enddo
            k = sumc
            do j=1, ncbas(i)
                k     = k+1
                bs(j) = c(k)
            enddo
            ! AB2-TYPE
            if( deg .eq. 2 )then
                if( i .eq. 1 )then
                    !           B-B BASIS
                    call basis_contract(1, bsorder(1), bs, r(1), y(1))
                    !###### CALCULATING ANALYTIC DERIVATIVES OF Y WITH RESPECT TO R IF DER=.TRUE.
                    if( der )then
                        call dbasis_contract(1, bsorder(1), bs, r(1), dydr(1))
                    endif
                else
                    !           A-B BASIS
                    do o=2, 3
                        call basis_contract(2, bsorder(2), bs, r(o), y(o))
                        !###### CALCULATING ANALYTIC DERIVATIVES OF Y WITH RESPECT TO R IF DER=.TRUE.
                        if( der )then
                            call dbasis_contract(2, bsorder(2), bs, r(o), dydr(o))
                        endif
                    enddo
                endif
            endif
            sumc = sumc+ncbas(i)
            deallocate(bs)
        enddo
        totnum = 0
        s      = 0
        do m=0, polorder
            mnum = 0
            do i=0, m
                do j=0, (m-i)
                    k = m-i-j
                    s = i+j+k
                    if( s .ne. i .and. s .ne. j .and. s .ne. k )then
                        if( moltyp .eq. "ABC" )then
                            totnum = totnum+1
                            mnum   = mnum+1
                            call permutabc(i, j, k, p, id)
                            do l=1, id
                                pol(totnum) = pol(totnum)+ (y(1)**(p(1,l))*y(2)**(p(2,l))*y(3)**(p(3,l)))
                                !###### CALCULATING ANALYTIC DERIVATIVES OF V WITH RESPECT TO Y IF DER=.TRUE.
                                if( der )then
                                    dvdy1(totnum) = dvdy1(totnum)+ (real(p(1,l))*y(1)**(p(1,l)-1)*y(2)**(p(2,l))* &
                                        & y(3)**(p(3,l)))
                                    dvdy2(totnum) = dvdy2(totnum)+ (y(1)**(p(1,l))*real(p(2,l))*y(2)**(p(2,l)-1)* &
                                        & y(3)**(p(3,l)))
                                    dvdy3(totnum) = dvdy3(totnum)+ (y(1)**(p(1,l))*y(2)**(p(2,l))*real(p(3,l))*y(3)** &
                                        & (p(3,l)-1))
                                endif
                            enddo
                            pol(totnum) = c(totnum)*pol(totnum)/real(id)
                            !###### MULTIPLYING THE CONTRIBUTIONS OF DVDY BY THE POLYNOMIAL COEFFS. IF DER=.TRUE.
                            if( der )then
                                dvdy1(totnum) = c(totnum)*dvdy1(totnum)/real(id)
                                dvdy2(totnum) = c(totnum)*dvdy2(totnum)/real(id)
                                dvdy3(totnum) = c(totnum)*dvdy3(totnum)/real(id)
                            endif
                        elseif( moltyp .eq. "AB2" )then
                            if( j .le. k )then
                                totnum = totnum+1
                                mnum   = mnum+1
                                call permutab2(i, j, k, p, id)
                                do l=1, id
                                    pol(totnum) = pol(totnum)+ (y(1)**(p(1,l))*y(2)**(p(2,l))*y(3)**(p(3,l)))
                                    !###### CALCULATING ANALYTIC DERIVATIVES OF V WITH RESPECT TO Y IF DER=.TRUE.
                                    if( der )then
                                        dvdy1(totnum) = dvdy1(totnum)+ (real(p(1,l))*y(1)**(p(1,l)-1)*y(2)**(p(2,l))* &
                                            & y(3)**(p(3,l)))
                                        dvdy2(totnum) = dvdy2(totnum)+ (y(1)**(p(1,l))*real(p(2,l))*y(2)**(p(2,l)-1)* &
                                            & y(3)**(p(3,l)))
                                        dvdy3(totnum) = dvdy3(totnum)+ (y(1)**(p(1,l))*y(2)**(p(2,l))*real(p(3,l))* &
                                            & y(3)**(p(3,l)-1))
                                    endif
                                enddo
                                pol(totnum) = c(totnum)*pol(totnum)/real(id)
                                !###### MULTIPLYING THE CONTRIBUTIONS OF DVDY BY THE POLYNOMIAL COEFFS. IF DER=.TRUE.
                                if( der )then
                                    dvdy1(totnum) = c(totnum)*dvdy1(totnum)/real(id)
                                    dvdy2(totnum) = c(totnum)*dvdy2(totnum)/real(id)
                                    dvdy3(totnum) = c(totnum)*dvdy3(totnum)/real(id)
                                endif
                            endif
                        elseif( moltyp .eq. "A3" )then
                            if( i .le. j .and. j .le. k )then
                                totnum = totnum+1
                                mnum   = mnum+1
                                call permuta3(i, j, k, p, id)
                                do l=1, id
                                    pol(totnum) = pol(totnum)+ (y(1)**(p(1,l))*y(2)**(p(2,l))*y(3)**(p(3,l)))
                                    !###### CALCULATING ANALYTIC DERIVATIVES OF V WITH RESPECT TO Y IF DER=.TRUE.
                                    if( der )then
                                        dvdy1(totnum) = dvdy1(totnum)+ (real(p(1,l))*y(1)**(p(1,l)-1)*y(2)**(p(2,l))* &
                                            & y(3)**(p(3,l)))
                                        dvdy2(totnum) = dvdy2(totnum)+ (y(1)**(p(1,l))*real(p(2,l))*y(2)**(p(2,l)-1)* &
                                            & y(3)**(p(3,l)))
                                        dvdy3(totnum) = dvdy3(totnum)+ (y(1)**(p(1,l))*y(2)**(p(2,l))*real(p(3,l))* &
                                            & y(3)**(p(3,l)-1))
                                    endif
                                enddo
                                pol(totnum) = c(totnum)*pol(totnum)/real(id)
                                !###### MULTIPLYING THE CONTRIBUTIONS OF DVDY BY THE POLYNOMIAL COEFFS. IF DER=.TRUE.
                                if( der )then
                                    dvdy1(totnum) = c(totnum)*dvdy1(totnum)/real(id)
                                    dvdy2(totnum) = c(totnum)*dvdy2(totnum)/real(id)
                                    dvdy3(totnum) = c(totnum)*dvdy3(totnum)/real(id)
                                endif
                            endif
                        endif
                    endif
                enddo
            enddo
        enddo
        pot = sum(pol)*repdamp(nx, r)
        !###### CALCULATING ANALYTIC DERIVATIVES OF V WITH RESPECT TO R IF DER=.TRUE.
        if( der )then
            dvdr(1) = sum(dvdy1)*dydr(1)
            dvdr(2) = sum(dvdy2)*dydr(2)
            dvdr(3) = sum(dvdy3)*dydr(3)
        else
            dvdr(1) = 1000
            dvdr(2) = 1000
            dvdr(3) = 1000
        endif
        deallocate(pol)
        deallocate(dvdy1, dvdy2, dvdy3)
    end subroutine chipr_triat

    ! DAMPING THE 3-BODY ENERGY TERM AT SHORT INTERNUCLEAR DISTANCES
    !> @brief Evaluate repdamp.
    real(wp) function repdamp( nx, r )
        implicit none
        integer  :: i, nx
        real(wp) :: r(nx), h(nx)
        real(wp) :: kappa, xi, r0
        r0    = 0.5e+00_wp
        kappa = 100.0e+00_wp
        xi    = 10.0e+00_wp
        do i=1, nx
            h(i) = (0.5e+00_wp*(1.00e+00_wp+tanh(kappa*(r(i)-r0))))
        enddo
        repdamp = (product(h))**(xi)
    end function

    !> @brief Evaluate chipr_sic.
    subroutine chipr_sic( r, pot, der, dvdr )
        implicit none
        integer, parameter    :: nc = 24
        integer               :: i, j
        integer               :: bsorder
        integer               :: polorder
        integer               :: ncbas, ncpol
        real(wp)              :: z(2)
        real(wp)              :: c(nc)
        real(wp), allocatable :: bs(:)
        real(wp)              :: y
        real(wp)              :: r, pot
        logical               :: der
        real(wp)              :: dydr
        real(wp)              :: dvdrpart1
        real(wp)              :: dvdrpart2
        real(wp)              :: dvdr
        z(  1)   = 0.60000000000000000000000000000000000e+01_wp
        z(  2)   = 0.14000000000000000000000000000000000e+02_wp
        c(  1)   = 0.74748573762006467052776415016523970e-02_wp
        c(  2)   = 0.13896486594960813509835872991970973e+00_wp
        c(  3)   = 0.44031454894917558817724057007580996e+01_wp
        c(  4)   = -0.13888389959650467062601819634437561e+04_wp
        c(  5)   = -0.39173482714575526188127696514129639e+05_wp
        c(  6)   = -0.43432062720686977263540029525756836e+06_wp
        c(  7)   = -0.21963770319024808704853057861328125e+07_wp
        c(  8)   = -0.49699009718037340790033340454101562e+07_wp
        c(  9)   = -0.17303256821271706372499465942382812e+08_wp
        c( 10)   = -0.10317362706312467157840728759765625e+09_wp
        c( 11)   = -0.20444473089682644605636596679687500e+09_wp
        c( 12)   = -0.25330130046192488074302673339843750e+09_wp
        c( 13)   = 0.95823067790508639812469482421875000e+09_wp
        c( 14)   = 0.11930971123467397689819335937500000e+11_wp
        c( 15)   = -0.12401090338018053160773490617430070e+00_wp
        c( 16)   = 0.12915091364993452199838586125224538e-01_wp
        c( 17)   = 0.37487079955892822769047967312872061e-01_wp
        c( 18)   = -0.17897493475958460749097866937518120e+04_wp
        c( 19)   = 0.46295762003455565025689111280371435e+00_wp
        c( 20)   = 0.13113020004292406106571888813050464e+01_wp
        c( 21)   = 0.84564735156863768406054759907419793e+00_wp
        c( 22)   = 0.42514362518898690668223139255132992e+00_wp
        c( 23)   = 0.12998712639233773735725208098301664e+01_wp
        c( 24)   = 0.15795636862866988536779899732209742e+01_wp
        bsorder  = 4
        polorder = 14
        ncbas    = 2*bsorder+2
        ncpol    = polorder
        allocate(bs(ncbas))
        do i=1, ncbas
            bs(i) = 0.00e+00_wp
        enddo
        do i=1, ncbas
            j     = ncpol+i
            bs(i) = c(j)
        enddo
        y   = 0.00e+00_wp
        pot = 0.00e+00_wp
        call basis_contract(1, bsorder, bs, r, y)
        do i=1, polorder
            pot = pot+(z(1)*z(2)/r)*c(i)*y**(real(i))
        enddo
        !###### CALCULATING ANALYTIC DERIVATIVES IF DER=.TRUE.
        if( der )then
            call dbasis_contract(1, bsorder, bs, r, dydr)
            dvdrpart1 = -pot/r
            dvdrpart2 = 0.00e+00_wp
            do i=1, polorder
                dvdrpart2 = dvdrpart2+(z(1)*z(2)/r)*c(i)*real(i)*y**(real(i-1))
            enddo
            dvdrpart2 = dvdrpart2*dydr
            dvdr      = dvdrpart1+dvdrpart2
        else
            dvdr = 1000
        endif
        deallocate(bs)
    end subroutine chipr_sic

    !> @brief Evaluate chipr_c2.
    subroutine chipr_c2( r, pot, der, dvdr )
        implicit none
        integer, parameter    :: nc = 22
        integer               :: i, j
        integer               :: bsorder
        integer               :: polorder
        integer               :: ncbas, ncpol
        real(wp)              :: z(2)
        real(wp)              :: c(nc)
        real(wp), allocatable :: bs(:)
        real(wp)              :: y
        real(wp)              :: r, pot
        logical               :: der
        real(wp)              :: dydr
        real(wp)              :: dvdrpart1
        real(wp)              :: dvdrpart2
        real(wp)              :: dvdr
        z(  1)   = 0.60000000000000000000000000000000000e+01_wp
        z(  2)   = 0.60000000000000000000000000000000000e+01_wp
        c(  1)   = 0.25400653490294206743316252072872885e-01_wp
        c(  2)   = 0.29205851999229807958169402581916074e-01_wp
        c(  3)   = 0.28585799210269775827431004699974437e-01_wp
        c(  4)   = 0.67709595572945802804953885356553656e-02_wp
        c(  5)   = -0.30171664669936672925620868568330479e-01_wp
        c(  6)   = -0.31193025388905736700051463117233652e-01_wp
        c(  7)   = 0.70567454605977492088086933108570520e-01_wp
        c(  8)   = 0.19492105542621596114827298151794821e+00_wp
        c(  9)   = 0.17268454528472909625946840606047772e+00_wp
        c( 10)   = 0.46786282573429871511905275838216767e-01_wp
        c( 11)   = -0.15662574345293944766410731972428039e-01_wp
        c( 12)   = -0.82749902555507275775381614835168875e-02_wp
        c( 13)   = -0.16136303779771361474604240981989278e-02_wp
        c( 14)   = -0.43664393003147911054284691090288106e+00_wp
        c( 15)   = -0.32332760335351227176658994721947238e+01_wp
        c( 16)   = 0.61344284466357297787908464670181274e+05_wp
        c( 17)   = 0.11859219475394039422511127668258268e+00_wp
        c( 18)   = 0.34535683308796008006424926861654967e+01_wp
        c( 19)   = 0.10842372088218057424313656156300567e+01_wp
        c( 20)   = 0.57107351824085317293366870217141695e+00_wp
        c( 21)   = 0.11869360172429590516429698254796676e+01_wp
        c( 22)   = 0.19410370886066858897578413234441541e+01_wp
        bsorder  = 4
        polorder = 12
        ncbas    = 2*bsorder+2
        ncpol    = polorder
        allocate(bs(ncbas))
        do i=1, ncbas
            bs(i) = 0.00e+00_wp
        enddo
        do i=1, ncbas
            j     = ncpol+i
            bs(i) = c(j)
        enddo
        y   = 0.00e+00_wp
        pot = 0.00e+00_wp
        call basis_contract(1, bsorder, bs, r, y)
        do i=1, polorder
            pot = pot+(z(1)*z(2)/r)*c(i)*y**(real(i))
        enddo
        !###### CALCULATING ANALYTIC DERIVATIVES IF DER=.TRUE.
        if( der )then
            call dbasis_contract(1, bsorder, bs, r, dydr)
            dvdrpart1 = -pot/r
            dvdrpart2 = 0.00e+00_wp
            do i=1, polorder
                dvdrpart2 = dvdrpart2+(z(1)*z(2)/r)*c(i)*real(i)*y**(real(i-1))
            enddo
            dvdrpart2 = dvdrpart2*dydr
            dvdr      = dvdrpart1+dvdrpart2
        else
            dvdr = 1000
        endif
        deallocate(bs)
    end subroutine chipr_c2

    !> @brief Evaluate permutabc.
    subroutine permutabc( i, j, k, p, id )
        implicit none
        integer :: i, j, k
        integer :: l, m, id
        integer :: inter(3)
        integer :: p(3,6)
        do l=1, 3
            do m=1, 6
                p(l,m) = 0
            enddo
        enddo
        inter(1) = i
        inter(2) = j
        inter(3) = k
        id       = 1
        p(1,1)   = inter(1)
        p(2,1)   = inter(2)
        p(3,1)   = inter(3)
    end subroutine permutabc

    !> @brief Evaluate permutab2.
    subroutine permutab2( i, j, k, p, id )
        implicit none
        integer :: i, j, k
        integer :: l, m, id
        integer :: inter(3)
        integer :: p(3,6)
        do l=1, 3
            do m=1, 6
                p(l,m) = 0
            enddo
        enddo
        inter(1) = i
        inter(2) = j
        inter(3) = k
        if( j .ne. k )then
            id     = 2
            p(1,1) = inter(1)
            p(2,1) = inter(2)
            p(3,1) = inter(3)
            p(1,2) = inter(1)
            p(2,2) = inter(3)
            p(3,2) = inter(2)
        else
            id     = 1
            p(1,1) = inter(1)
            p(2,1) = inter(2)
            p(3,1) = inter(3)
        endif
    end subroutine permutab2

    !> @brief Evaluate permuta3.
    subroutine permuta3( i, j, k, p, id )
        implicit none
        integer :: i, j, k
        integer :: l, m, id
        integer :: inter(3)
        integer :: p(3,6)
        do l=1, 3
            do m=1, 6
                p(l,m) = 0
            enddo
        enddo
        inter(1) = i
        inter(2) = j
        inter(3) = k
        if( i .eq. j.and.j .eq. k.and.i .eq. k )then
            id     = 1
            p(1,1) = inter(1)
            p(2,1) = inter(2)
            p(3,1) = inter(3)
        elseif( i .ne. j.and.j .ne. k.and.i .ne. k )then
            id     = 6
            p(1,1) = inter(1)
            p(2,1) = inter(2)
            p(3,1) = inter(3)
            p(1,2) = inter(2)
            p(2,2) = inter(1)
            p(3,2) = inter(3)
            p(1,3) = inter(3)
            p(2,3) = inter(2)
            p(3,3) = inter(1)
            p(1,4) = inter(1)
            p(2,4) = inter(3)
            p(3,4) = inter(2)
            p(1,5) = p(1,2)
            p(2,5) = p(3,2)
            p(3,5) = p(2,2)
            p(1,6) = p(1,3)
            p(2,6) = p(3,3)
            p(3,6) = p(2,3)
        elseif( i .eq. j )then
            id     = 3
            p(1,1) = inter(1)
            p(2,1) = inter(2)
            p(3,1) = inter(3)
            p(1,2) = inter(3)
            p(2,2) = inter(2)
            p(3,2) = inter(1)
            p(1,3) = inter(1)
            p(2,3) = inter(3)
            p(3,3) = inter(2)
        elseif( j .eq. k )then
            id     = 3
            p(1,1) = inter(1)
            p(2,1) = inter(2)
            p(3,1) = inter(3)
            p(1,2) = inter(2)
            p(2,2) = inter(1)
            p(3,2) = inter(3)
            p(1,3) = inter(3)
            p(2,3) = inter(2)
            p(3,3) = inter(1)
        elseif( i .eq. k )then
            id     = 3
            p(1,1) = inter(1)
            p(2,1) = inter(2)
            p(3,1) = inter(3)
            p(1,2) = inter(2)
            p(2,2) = inter(1)
            p(3,2) = inter(3)
            p(1,3) = inter(1)
            p(2,3) = inter(3)
            p(3,3) = inter(2)
        endif
    end subroutine permuta3

    !> @brief Evaluate polnc.
    subroutine polnc( order, moltyp, nc )
        implicit none
        integer          :: i, j, k, m, s
        integer          :: nc, mnum, order
        character(len=3) :: moltyp
        nc = 0
        s  = 0
        do m=0, order
            mnum = 0
            do i=0, m
                do j=0, (m-i)
                    k = m-i-j
                    s = i+j+k
                    if( s .ne. i .and. s .ne. j .and. s .ne. k )then
                        if( moltyp .eq. "ABC" )then
                            nc   = nc+1
                            mnum = mnum+1
                        elseif( moltyp .eq. "AB2" )then
                            if( j .le. k )then
                                nc   = nc+1
                                mnum = mnum+1
                            endif
                        elseif( moltyp .eq. "A3" )then
                            if( i .le. j .and. j .le. k )then
                                nc   = nc+1
                                mnum = mnum+1
                            endif
                        endif
                    endif
                enddo
            enddo
        enddo
    end subroutine polnc

    !> @brief Evaluate basis_contract.
    subroutine basis_contract( deg, m, c, r, yval )
        implicit none
        integer  :: i, j, deg
        integer  :: m
        real(wp) :: rref0, zeta
        real(wp) :: c(2*m+2)
        real(wp) :: gama(m), val(m)
        real(wp) :: r, yval
        do i=1, m
            gama(i) = c(m+i)
        enddo
        rref0 = c(2*m+1)
        zeta  = c(2*m+2)
        do i=1, m-1
            call phisecbasis(deg, i, rref0, zeta, gama(i), 1, r, val(i))
        enddo
        do i=m, m
            call phicsecbasis(deg, i, rref0, zeta, gama(i), 1, 6, r, val(i))
        enddo
        yval = 0.00e+00_wp
        do j=1, m
            yval = yval+c(j)*val(j)
        enddo
    end subroutine basis_contract

    !> @brief Evaluate phisecbasis.
    subroutine phisecbasis( deg, ind, rref0, zeta, gama, eta, r, val )
        implicit none
        integer  :: deg, ind, eta
        real(wp) :: rref0, zeta, rrefind
        real(wp) :: gama, r, val, rho
        rrefind = orig(ind, zeta, rref0)
        rho     = (r-rrefind)
        val     = (sech(gama*rho))**(real(eta))
    end subroutine phisecbasis

    !> @brief Evaluate phicsecbasis.
    subroutine phicsecbasis( deg, ind, rref0, zeta, gama, eta, lr, r, val )
        implicit none
        integer  :: deg, ind, lr, eta
        real(wp) :: rref0, zeta, rrefind
        real(wp) :: gama, r, val, rho
        real(wp) :: beta, fac
        beta    = 1.00e+00_wp/5.0e+00_wp
        rrefind = orig(ind, zeta, rref0)
        rho     = (r-rrefind)
        fac     = (tanh(beta*r)/r)**(real(lr))
        val     = fac*(sech(gama*rho))**(real(eta))
    end subroutine phicsecbasis

    !> @brief Evaluate dbasis_contract.
    subroutine dbasis_contract( deg, m, c, r, dydr )
        implicit none
        integer  :: i, j, deg
        integer  :: m
        real(wp) :: rref0, zeta
        real(wp) :: c(2*m+2)
        real(wp) :: gama(m), dphidr(m)
        real(wp) :: r, dydr
        do i=1, m
            gama(i) = c(m+i)
        enddo
        rref0 = c(2*m+1)
        zeta  = c(2*m+2)
        do i=1, m-1
            call dphisecbasis(deg, i, rref0, zeta, gama(i), 1, r, dphidr(i))
        enddo
        do i=m, m
            call dphicsecbasis(deg, i, rref0, zeta, gama(i), 1, 6, r, dphidr(i))
        enddo
        dydr = 0.00e+00_wp
        do j=1, m
            dydr = dydr+c(j)*dphidr(j)
        enddo
    end subroutine dbasis_contract

    !> @brief Evaluate dphisecbasis.
    subroutine dphisecbasis( deg, ind, rref0, zeta, gama, eta, r, dphidr )
        implicit none
        integer  :: deg, ind, eta
        real(wp) :: rref0, zeta, rrefind
        real(wp) :: gama, r, rho
        real(wp) :: part1, part2
        real(wp) :: dphidr
        rrefind = orig(ind, zeta, rref0)
        rho     = (r-rrefind)
        part1   = (sech(gama*rho))**(real(eta))
        part2   = (tanh(gama*rho))
        dphidr  = -(real(eta))*gama*part1*part2
    end subroutine dphisecbasis

    !> @brief Evaluate dphicsecbasis.
    subroutine dphicsecbasis( deg, ind, rref0, zeta, gama, eta, lr, r, dphidr )
        implicit none
        integer  :: deg, ind, lr, eta
        real(wp) :: rref0, zeta, rrefind
        real(wp) :: gama, r, rho
        real(wp) :: beta
        real(wp) :: fac1part1, fac2part1
        real(wp) :: fac3part1, fac1part2
        real(wp) :: fac2part2, fac3part2
        real(wp) :: part1, part2
        real(wp) :: dphidr
        beta      = 1.00e+00_wp/5.0e+00_wp
        rrefind   = orig(ind, zeta, rref0)
        rho       = (r-rrefind)
        fac1part1 = (tanh(beta*r)/r)**(real(lr-1))
        fac2part1 = (beta*(sech(beta*r))**(2)/r)-(tanh(beta*r)/r**2)
        fac3part1 = (sech(gama*rho))**(real(eta))
        part1     = (real(lr))*fac1part1*fac2part1*fac3part1
        fac1part2 = (sech(gama*rho))**(real(eta))
        fac2part2 = (tanh(gama*rho))
        fac3part2 = (tanh(beta*r)/r)**(real(lr))
        part2     = -(real(eta))*gama*fac1part2*fac2part2*fac3part2
        dphidr    = part1+part2
    end subroutine dphicsecbasis

    !> @brief Evaluate orig.
    real(wp) function orig( ind, zeta, rref0 )
        implicit none
        integer  :: ind
        real(wp) :: zeta, rref0
        orig = zeta*(rref0)**(real(ind)-1.0e+00_wp)
    end function orig

    !> @brief Evaluate sech.
    real(wp) function sech( x )
        implicit none
        real(wp) :: x
        sech = 1.00e+00_wp/(cosh(x))
    end function sech
end module chempeslib_sic2_rocha_chipr_support
