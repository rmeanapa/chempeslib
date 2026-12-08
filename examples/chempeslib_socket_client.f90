!> @brief Request energies, gradients, Hessians, and electronic couplings over TCP.
program chempeslib_socket_client
    use, intrinsic :: iso_c_binding,     only: c_int
    use, intrinsic :: iso_fortran_env,   only: real64
    use chempeslib_socket_client_support, only: close_socket, connect_tcp, decode_real_array, &
        evaluate_geometry, extract_integer, has_json_true, numerical_hessian, read_xyz, &
        receive_message, require, send_message, verify_metadata
    implicit none
    real(real64), parameter :: angstrom_to_bohr = 1.0_real64/0.529177210544_real64
    character(len=256)      :: argument, geometry_path, host, representation, &
        surface_name, system_name, units
    character(len=8), allocatable :: symbols(:)
    character(len=:), allocatable :: response
    real(real64), allocatable     :: coordinates(:,:), energy(:), gradient(:), hessian(:,:,:), &
        matrix(:), coupling(:)
    real(real64)   :: hessian_step
    integer(c_int) :: file_descriptor
    integer        :: argument_count, port, request_id, state_count
    logical        :: coupling_available, diabatic_available, present
    argument_count = command_argument_count()
    if( argument_count < 3 )then
        write(*, '(a)') "Usage: chempeslib_socket_client SYSTEM SURFACE GEOMETRY.xyz "// &
            "[HOST] [PORT] [auto|adiabatic|diabatic] [angstrom|bohr] [HESSIAN_STEP_BOHR]"
        stop 2
    endif
    call get_command_argument(1, system_name)
    call get_command_argument(2, surface_name)
    call get_command_argument(3, geometry_path)
    host           = "127.0.0.1"
    port           = 8021
    representation = "auto"
    units          = "angstrom"
    hessian_step   = 1.0e-3_real64
    if( argument_count >= 4 ) call get_command_argument(4, host)
    if( argument_count >= 5 )then
        call get_command_argument(5, argument)
        read(argument, *) port
    endif
    if( argument_count >= 6 ) call get_command_argument(6, representation)
    if( argument_count >= 7 ) call get_command_argument(7, units)
    if( argument_count >= 8 )then
        call get_command_argument(8, argument)
        read(argument, *) hessian_step
    endif
    call require(trim(units) == "angstrom" .or. trim(units) == "bohr", &
        "coordinate units must be angstrom or bohr")
    call read_xyz(trim(geometry_path), symbols, coordinates)
    if( trim(units) == "angstrom" ) coordinates = coordinates*angstrom_to_bohr
    file_descriptor = connect_tcp(trim(host), port)
    call send_message(file_descriptor, &
        '{"operation":"hello","protocol":"chempeslib-pes","version":2}')
    response = receive_message(file_descriptor)
    call verify_metadata(response, trim(system_name), trim(surface_name), symbols)
    state_count        = extract_integer(response, "state_count")
    coupling_available = has_json_true(response, "nonadiabatic_coupling")
    diabatic_available = has_json_true(response, "diabatic_matrix")
    if( trim(representation) == "auto" )then
        if( diabatic_available )then
            representation = "diabatic"
        else
            representation = "adiabatic"
        endif
    endif
    call require(trim(representation) == "adiabatic" .or. trim(representation) == "diabatic", &
        "representation must be auto, adiabatic, or diabatic")
    if( trim(representation) == "diabatic" ) call require(diabatic_available, &
        "provider does not expose a diabatic matrix")
    request_id = 1
    call evaluate_geometry(file_descriptor, coordinates, trim(representation), &
        coupling_available .and. trim(representation) == "adiabatic", request_id, response)
    if( trim(representation) == "adiabatic" )then
        call decode_real_array(response, "energy", energy, present)
        call require(present .and. size(energy) == state_count, "provider returned invalid energies")
        call decode_real_array(response, "gradient", gradient, present)
        call require(present .and. size(gradient) == state_count*size(coordinates), &
            "provider returned an invalid gradient")
        call decode_real_array(response, "nonadiabatic_coupling", coupling, present)
    else
        call decode_real_array(response, "diabatic_matrix", matrix, present)
        call require(present .and. size(matrix) == state_count*state_count, &
            "provider returned an invalid diabatic matrix")
        call decode_real_array(response, "diabatic_gradient", gradient, present)
        call require(present .and. size(gradient) == state_count*state_count*size(coordinates), &
            "provider returned an invalid diabatic gradient")
    endif
    call numerical_hessian(file_descriptor, coordinates, trim(representation), state_count, &
        hessian_step, request_id, hessian)
    call report_results(trim(system_name), trim(surface_name), symbols, trim(representation), &
        state_count, energy, matrix, gradient, coupling, hessian, coupling_available)
    call send_message(file_descriptor, '{"operation":"close"}')
    response = receive_message(file_descriptor)
    call require(index(response, '"status":"ok"') > 0, "provider did not acknowledge closure")
    call close_socket(file_descriptor)

    contains

    !> @brief Print all returned quantities with explicit indices and atomic units.
    subroutine report_results( system, surface, atom_symbols, electronic_representation, states, &
            adiabatic_energy, diabatic_matrix, derivative, electronic_coupling, second_derivative, has_coupling )
        character(len=*), intent(in)          :: system, surface, atom_symbols(:), electronic_representation
        integer, intent(in)                   :: states
        real(real64), allocatable, intent(in) :: adiabatic_energy(:), diabatic_matrix(:), &
            derivative(:), electronic_coupling(:), second_derivative(:,:,:)
        logical, intent(in) :: has_coupling
        integer             :: atom, block, coordinate, coordinate_count, &
            direction, first_state, second_state
        coordinate_count = 3*size(atom_symbols)
        write(*, '(a)') "CHEMPESLIB socket evaluation"
        write(*, '(a)') "  System:         "//trim(system)
        write(*, '(a)') "  Surface:        "//trim(surface)
        write(*, '(a)') "  Representation: "//trim(electronic_representation)
        if( electronic_representation == "adiabatic" )then
            write(*, '(a)') "ENERGY [hartree]"
            do first_state = 1, states
                write(*, '(i5,1x,es24.16)') first_state, adiabatic_energy(first_state)
            enddo
            write(*, '(a)') "GRADIENT [state, atom, xyz; hartree/bohr]"
            call print_derivative(derivative, states, coordinate_count)
            if( has_coupling .and. allocated(electronic_coupling) )then
                write(*, '(a)') "NONADIABATIC_COUPLING [state, state, atom, xyz; 1/bohr]"
                do first_state = 1, states
                    do second_state = 1, states
                        block = (first_state-1)*states+second_state
                        do coordinate = 1, coordinate_count
                            atom      = (coordinate-1)/3+1
                            direction = mod(coordinate-1, 3)+1
                            write(*, '(4i5,1x,es24.16)') first_state, second_state, atom, direction, &
                                electronic_coupling((block-1)*coordinate_count+coordinate)
                        enddo
                    enddo
                enddo
            endif
        else
            write(*, '(a)') "DIABATIC_MATRIX [state, state; hartree]"
            do first_state = 1, states
                do second_state = 1, states
                    block = (first_state-1)*states+second_state
                    write(*, '(2i5,1x,es24.16)') first_state, second_state, diabatic_matrix(block)
                enddo
            enddo
            write(*, '(a)') "DIABATIC_COUPLING [off-diagonal state, state; hartree]"
            do first_state = 1, states
                do second_state = 1, states
                    if( first_state /= second_state )then
                        block = (first_state-1)*states+second_state
                        write(*, '(2i5,1x,es24.16)') first_state, second_state, diabatic_matrix(block)
                    endif
                enddo
            enddo
            write(*, '(a)') "DIABATIC_GRADIENT [state pair, atom, xyz; hartree/bohr]"
            call print_derivative(derivative, states*states, coordinate_count)
        endif
        write(*, '(a)') "HESSIAN [electronic block, Cartesian i, Cartesian j; hartree/bohr^2]"
        do block = 1, size(second_derivative, 1)
            do coordinate = 1, coordinate_count
                do direction = 1, coordinate_count
                    write(*, '(3i6,1x,es24.16)') block, coordinate, direction, &
                        second_derivative(block, coordinate, direction)
                enddo
            enddo
        enddo
    end subroutine report_results

    !> @brief Print a C-order derivative vector as electronic block, atom, and direction.
    subroutine print_derivative( derivative, block_count, coordinate_count )
        real(real64), intent(in) :: derivative(:)
        integer, intent(in)      :: block_count, coordinate_count
        integer                  :: atom, block, coordinate, direction
        do block = 1, block_count
            do coordinate = 1, coordinate_count
                atom      = (coordinate-1)/3+1
                direction = mod(coordinate-1, 3)+1
                write(*, '(4i5,1x,es24.16)') block, atom, direction, coordinate, &
                    derivative((block-1)*coordinate_count+coordinate)
            enddo
        enddo
    end subroutine print_derivative
end program chempeslib_socket_client
