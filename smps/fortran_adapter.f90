! Adapter for the bundled Gassmann reader; see docs/SMPSREAD.F90 for its license.
! Run in a separate process because the legacy reader owns global allocatables.
program smps_adapter
    use smps_reader
    use smps_data
    use io_handling
    use tree_builder, only: makede
    implicit none
    integer :: ierr, expl, irtemp, ictemp, output, n, p, j, k, ancestor, block, col, entry, nr, nv
    character(255) :: basename, destination, logfile

    call get_command_argument(1, basename)
    call get_command_argument(2, destination)
    call get_command_argument(3, logfile)
    if (len_trim(basename) == 0 .or. len_trim(destination) == 0) stop 2
    call initialize()
    call ioprep(1)
    timfil = trim(basename)//'.tim'
    corfil = trim(basename)//'.cor'
    stofil = trim(basename)//'.sto'
    quafil = corfil
    iolog = 19
    open(unit=iolog, file=trim(logfile), status='replace', action='write')
    open(newunit=output, file=trim(destination), status='replace', action='write')
    write(output, '(a)') 'SMPS-ADAPTER-1'
    ierr = 0
    call intime(expl, irtemp, ictemp, ierr)
    if (ierr /= 0 .or. timstat /= 0) stop 3
    if (len_trim(probnm) == 0) probnm=dots
    call incore(expl+1, irtemp, ictemp, ierr)
    if (ierr /= 0 .or. corstat /= 0) stop 4
    call export_model()
    call instoc(ierr)
    if (ierr /= 0 .or. stostat /= 0) stop 5
    if (stfile == 3) then
        call makede(ierr)
        if (ierr /= 0) stop 6
    else if (stfile == 4) then
        write(iolog, '(a)') 'Adapter does not discretize continuous distributions.'
        stop 7
    end if
    call export_model()
    write(output, *) lastlf
    do j=1,lastlf
        write(output, '(a)') scenario_name(j)
        write(output, *) leafnd(j)
    end do
    write(output, '(a)') 'END'
    close(output)
    close(iolog)

contains

    subroutine initialize()
        integer, parameter :: limit = 100000000
        iznode=64; mxnode=limit
        izalmn=65536; mxalmn=limit
        izacol=8192; mxacol=limit
        izablk=256; mxablk=limit
        izdrhs=8192; mxdrhs=limit
        izcost=8192; mxcost=limit
        izbnds=16384; mxbnds=limit
        izvnam=16384; mxvnam=limit
        izchar=131072; mxchar=limit
        izstyp=64; mxstyp=limit
        izvtyp=16384; mxvtyp=limit
        izqlmn=4096; mxqlmn=limit
        izqcol=4096; mxqcol=limit
        izqblk=256; mxqblk=limit
        izdlmn=4096; mxdlmn=limit
        izdcol=4096; mxdcol=limit
        izrand=1024; mxrand=limit
        izrpar=8192; mxrpar=limit
        izipar=8192; mxipar=limit
        izlpar=8192; mxlpar=limit
        izstoc=4096; mxstoc=limit
        izalias=1024; mxalias=limit
        izccon=64; mxccon=limit
        izccro=1024; mxccro=limit
        izccnm=64; mxccnm=limit
        iznicc=64; mxnicc=limit
        izcplq=1024; mxcplq=limit
        izscen=64; mxscen=limit
        izchsc=8192; mxchsc=limit
        iztper=32; mxtper=1024
        izrowp=512; mxrowp=limit
        izcolp=512; mxcolp=limit
        izrows=16384; mxrows=limit
        izcols=16384; mxcols=limit
        izanzb=4096; mxanzb=limit
        izqnzb=4096; mxqnzb=limit
        izrtyp=16384; mxrtyp=limit
        izcopy=1024; mxcopy=limit
        lasta=0; lastca=0; lastba=0; lastr=0; lastc=0
        lastbd=0; lastnm=0; lastch=0; lastvp=0; nofsos=0
        lastq=0; lastqc=0; lastqb=0; nqprof=0
        lastd=0; lastdc=0; nrvar=0; lrpar=0; lipar=0; llpar=0
        nstelm=0; nalias=0; lchance=0; izccon=64; njoint=0
        licc=0; lastplq=0; lastlf=0; nschar=0
        qmat=.false.; freeform=.true.; purelp=.true.; resize=.true.
        allow_gc=.false.; have_gc=.false.; have_plqp=.false.; chng_blks=.false.
        markov=.true.
        drhs=dots; dbound=dots; drange=dots; probnm=dots; dchance=dots
        objnam=dots; dsim=dots; drob=dots; dplq=dots; dicc=dots
        plinf=1d30; ztolin=1d-12; defub=plinf; deflb=0d0
        necho1=0; treefmt=0; stfile=0; timstat=0; corstat=0; stostat=0
        slvcnd=0; maxrow=0; maxcol=0; maxrhs=0; lenobj=8; iobj1=0
        npseen=0; nper=0; iobj=0; inode=0; iper=0; nrows=0; ncols=0
        nglobc=0; ndelem=0; ndcolm=0
    end subroutine

    subroutine export_model()
        integer :: active_nodes
        if (nqprof /= 0 .or. lchance /= 0 .or. licc /= 0 .or. have_plqp .or. have_gc .or. nofsos /= 0) then
            write(iolog, '(a)') 'Adapter supports linear/integer recourse without Q, CHANCE, ICC, PLINQUAD, global rows or SOS.'
            stop 8
        end if
        write(output, '(a)') trim(probnm)
        write(output, '(a)') trim(objnam)
        active_nodes=0
        do n=1,nodes
            if (root_node(n) == irnge0(1)) active_nodes=active_nodes+1
        end do
        write(output, *) nper, active_nodes
        do p=1,nper
            write(output, '(a)') trim(dtime(p))
        end do
        do n=1,nodes
            if (root_node(n) /= irnge0(1)) cycle
            p=1
            ancestor=nodeinfo(n)%ianctr
            do while (ancestor > 0)
                p=p+1
                ancestor=nodeinfo(ancestor)%ianctr
            end do
            nr=nodeinfo(n)%nrow
            nv=nodeinfo(n)%ncol-nr
            write(output, *) n, nodeinfo(n)%ianctr, p, nr, nv
            write(output, '(es26.17e3)') nodeinfo(n)%prob
            do j=1,nr
                write(output, '(a)') model_name(nodeinfo(n)%knames+j)
                write(output, '(3es26.17e3)') rhs(nodeinfo(n)%krhs+j), &
                    xlb(nodeinfo(n)%kbound+j), xub(nodeinfo(n)%kbound+j)
                write(output, *) vartyp(nodeinfo(n)%varptr+j)
            end do
            do j=1,nv
                write(output, '(a)') model_name(nodeinfo(n)%knames+nr+j)
                write(output, '(3es26.17e3)') cost(nodeinfo(n)%kcost+j), &
                    xlb(nodeinfo(n)%kbound+nr+j), xub(nodeinfo(n)%kbound+nr+j)
                write(output, *) vartyp(nodeinfo(n)%varptr+nr+j)
            end do
            k=p
            if (markov) k=min(p,2)
            write(output, *) k
            ancestor=n
            do j=1,k
                block=kdata(n)+j
                write(output, *) ancestor, nelma(block)
                do col=1,nodeinfo(ancestor)%ncol-nodeinfo(ancestor)%nrow
                    do entry=la(kcola(block)+col),la(kcola(block)+col+1)-1
                        write(output, '(2i12,es26.17e3)') ia(kelma(block)+entry), col, a(kelma(block)+entry)
                    end do
                end do
                ancestor=nodeinfo(ancestor)%ianctr
            end do
        end do
    end subroutine

    integer function root_node(number) result(root)
        integer, intent(in) :: number
        root=number
        do while (nodeinfo(root)%ianctr > 0)
            root=nodeinfo(root)%ianctr
        end do
    end function

    function model_name(index) result(text)
        integer, intent(in) :: index
        character(255) :: text
        integer :: pos, length
        text=''
        length=name1(index+1)-name1(index)
        if (length > len(text) .or. length < 0) stop 9
        do pos=1,length
            text(pos:pos)=qnames(name1(index)+pos-1)
        end do
        text=trim(text)
    end function

    function scenario_name(index) result(text)
        integer, intent(in) :: index
        character(255) :: text
        integer :: pos, length
        text=''
        length=kscnam(index+1)-kscnam(index)
        if (length > len(text) .or. length < 0) stop 10
        do pos=1,length
            text(pos:pos)=qscnam(kscnam(index)+pos)
        end do
    end function
end program
