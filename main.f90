program main
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none
    
    ! 定数
    integer, parameter :: dp = real64
    real(dp), parameter :: PI = 4.0_dp * atan(1.0_dp)

    ! パラメタ
    real(dp) :: xmin,xmax,r,k0,sigma_k,mutation_event_prob,sigma_mutation,initial_x,sigma_initial,sigma_c
    integer :: Meshnum,max_iteration,unitnum,mutation_interval,seed,population_normalizing_factor,outputinterval

    ! 変数
    real(dp) :: u
    integer :: i,j,idx,nseed
    real(dp),allocatable :: traits(:),population(:),competition(:,:),K_values(:),mutation_prob(:,:)
    integer,allocatable :: seed_array(:)
    character(len=50) :: filename

    ! namelist
    namelist /params/ xmin,xmax,r,k0,sigma_k,Meshnum,mutation_interval,population_normalizing_factor, &
    max_iteration,sigma_mutation,sigma_initial,initial_x,outputinterval,seed,sigma_c,filename
    read(*,nml=params)

    ! 諸々の初期設定
    call random_seed(size=nseed)
    allocate(seed_array(nseed))
    seed_array = seed + [(i, i=1, nseed)]
    call random_seed(put=seed_array) !乱数生成期の準備
    mutation_event_prob = 1.0_dp/real(mutation_interval,dp)
    allocate(traits(Meshnum),population(Meshnum))
    do i = 1,Meshnum
        traits(i) = xmin + (xmax-xmin)/real(Meshnum,dp)*(real(i,dp)-0.5_dp)
    end do

    ! 初期個体頻度の設定
    population = 0.0_dp
    idx = minloc(abs(traits-initial_x),dim=1)
    population(idx) = K(traits(idx))

    ! 計算用のカーネルの生成
    allocate(competition(Meshnum,Meshnum),mutation_prob(Meshnum,Meshnum),K_values(Meshnum))
    do j = 1,Meshnum
        do i = 1,Meshnum
            competition(i,j) = C(traits(i),traits(j))
            if (abs(traits(i)-traits(j)) <= 3.0_dp*sigma_mutation) then
                mutation_prob(i,j) = Normal(traits(i)-traits(j),0.0_dp,sigma_mutation) !規格化はしない（抽選の時に勝手に規格化されるので。）
            else
                mutation_prob(i,j) = 0.0_dp
            end if
        end do
        K_values(j) = K(traits(j))
    end do

    ! mainループ 
    write(*,'("sigma_c=",f0.4)') sigma_c
    open(newunit=unitnum,file=filename,status="replace",action="write")
    write(unitnum,*) "i",traits
    write(unitnum,*) 0,population
    do i = 1,max_iteration

        ! 世代の更新
        call update_population(population)

        ! 突然変異
        call random_number(u)
        if (u < mutation_event_prob) then
            call mutate(population)
        end if
        
        ! 出力
        if (modulo(i,outputinterval)==0) then
            write(unitnum,*) i,population
        end if
        if (mod(i,max_iteration/10) == 0) then
            write(*, '(i3, "% completed")') i*100/max_iteration
        end if

    end do
    close(unitnum)


    stop
    contains

    function K(x) result(val)
        real(dp),intent(in) :: x
        real(dp) :: val
        val = k0 * exp(-x*x/2.0_dp/sigma_k/sigma_k)
    end function

    function C(xi,xj) result(val)
        real(dp),intent(in) :: xi,xj
        real(dp) :: val
        val = exp(-(xi-xj)*(xi-xj)/2.0_dp/sigma_c/sigma_c)
    end function

    function Normal(x,mean,sd) result(val)
        real(dp),intent(in) :: x,mean,sd
        real(dp) :: val
        val = exp(-0.5_dp*((x-mean)/sd)**2)/(sd*sqrt(2.0_dp*PI))
    end function

    subroutine update_population(population)
        real(dp), intent(inout) :: population(Meshnum)
        real(dp) :: competition_load(Meshnum)
        integer :: k

        ! 個体数が0でないところだけ競争の影響を考えればいい（計算量削減）
        competition_load = 0.0_dp
        do k = 1,Meshnum
            if (population(k) == 0.0_dp) cycle
            competition_load = competition_load + competition(:,k)*population(k)
        end do
        ! 更新
        population = population + r*population*(1.0_dp-competition_load/K_values)

    end subroutine update_population

    subroutine mutate(population)
        real(dp), intent(inout) :: population(Meshnum)
        real(dp) :: mutation_mass,tempval
        integer :: parent_id, mutant_id,k

        ! 突然変異が起きる形質の抽選（全個体の中からランダムに選ばれる、多いほど可能性が高い）
        call random_number(u)
        u = u*sum(population)
        tempval = 0.0_dp
        parent_id = Meshnum
        do k = 1,Meshnum
            tempval = tempval + population(k)
            if (tempval > u) then
                parent_id = k
                exit
            end if
        end do

        ! 突然変異先の形質の抽選
        call random_number(u)
        u = u*sum(mutation_prob(:,parent_id))
        tempval = 0.0_dp
        mutant_id = Meshnum
        do k = 1,Meshnum
            tempval = tempval + mutation_prob(k,parent_id)
            if (tempval > u) then
                mutant_id = k
                exit
            end if
        end do

        mutation_mass = 1.0_dp/real(population_normalizing_factor,dp)
        if (population(parent_id) < mutation_mass) return
        population(parent_id) = population(parent_id) - mutation_mass
        population(mutant_id) = population(mutant_id) + mutation_mass

    end subroutine mutate




end program main
