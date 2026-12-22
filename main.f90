program main
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none
    
    integer, parameter :: dp = real64
    real(dp), parameter :: PI = 4.0_dp * atan(1.0_dp)

    ! パラメタ
    real(dp) :: xmin,xmax,r,k0,sigma_k,mutation_event_prob,sigma_mutation,initial_x,sigma_initial,sigma_c
    integer :: Meshnum,max_iteration,unitnum,mutation_interval,seed,population_normalizing_factor,outputinterval

    ! 変数
    real(dp) :: u
    integer :: i,j,idx
    real(dp),allocatable :: traits(:),population(:),competition(:,:),K_values(:),mutation_prob(:,:)

    namelist /params/ xmin,xmax,r,k0,sigma_k,Meshnum,mutation_interval,population_normalizing_factor, &
    max_iteration,sigma_mutation,sigma_initial,initial_x,outputinterval,seed

    call random_seed(seed)

    !=======================================
    ! xmin = -2.0_dp
    ! xmax = 2.0_dp
    ! r = 1.0_dp
    ! k0 = 1.0_dp
    ! sigma_k = 1.0_dp
    ! Meshnum = 1000
    ! mutation_interval = 500
    ! population_normalizing_factor = 10000 !population=1として計算しているが、実際にはpopulation_normalizing_factorだけの個体数がいると考える。
    ! max_iteration = 500000
    ! sigma_mutation=0.03_dp
    ! sigma_initial = 0.03_dp
    ! initial_x = -0.8_dp
    ! outputinterval = 100
    mutation_event_prob = 1.0_dp/real(mutation_interval,dp)
    ! !=======================================

    ! !=======================================
    ! sigma_c = 0.7_dp
    !=======================================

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
            mutation_prob(i,j) = Normal(traits(i)-traits(j),0.0_dp,sigma_mutation)
        end do
        K_values(j) = K(traits(j))
    end do

    ! mainループ !
    write(filename, '("./data/points_N", i0,"p",i0, ".dat")') N,p
    open(newunit=unitnum,file="./data/population_sigma_c=1p0.dat",status="replace",action="write")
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
            write(*,*) i, "/" ,max_iteration
            write(unitnum,*) i,population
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
        real(dp) :: d_population(Meshnum)
        d_population = r*population*(1.0_dp-matmul(competition,population)/K_values)
        population = population + d_population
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
        population(parent_id) = population(parent_id) - mutation_mass
        population(mutant_id) = population(mutant_id) + mutation_mass

    end subroutine mutate




end program main
