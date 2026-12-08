!> @brief Provide command-line helpers around the reusable native Fortran socket wire layer.
module chempeslib_socket_client_support
    use, intrinsic :: iso_c_binding,   only: c_int
    use, intrinsic :: iso_fortran_env, only: error_unit, real64
    use chempeslib_socket_wire,         only: close_socket, wire_connect_tcp => connect_tcp, &
        wire_decode_real64_array => decode_real64_array, wire_encode_real64_array => encode_real64_array, &
        wire_receive_message => receive_message, wire_send_message => send_message
    use chempeslib_status, only: chempeslib_status_t
    implicit none
    private
    public :: close_socket
    public :: connect_tcp
    public :: decode_real_array
    public :: evaluate_geometry
    public :: extract_integer
    public :: has_json_true
    public :: numerical_hessian
    public :: read_xyz
    public :: receive_message
    public :: require
    public :: send_message
    public :: verify_metadata

    contains

    !> @brief Connect to one numeric IPv4 CHEMPESLIB provider endpoint.
    function connect_tcp( host, port ) result(file_descriptor)
        character(len=*), intent(in) :: host
        integer, intent(in)          :: port
        integer(c_int)               :: file_descriptor
        type(chempeslib_status_t)     :: status
        call wire_connect_tcp(host, port, file_descriptor, status)
        call require(.not. status%failed(), status%message)
    end function connect_tcp

    !> @brief Send one protocol message through the reusable wire layer.
    subroutine send_message( file_descriptor, message )
        integer(c_int), intent(in)   :: file_descriptor
        character(len=*), intent(in) :: message
        type(chempeslib_status_t)     :: status
        call wire_send_message(file_descriptor, message, status)
        call require(.not. status%failed(), status%message)
    end subroutine send_message

    !> @brief Receive one protocol message through the reusable wire layer.
    function receive_message( file_descriptor ) result(message)
        integer(c_int), intent(in)    :: file_descriptor
        character(len=:), allocatable :: message
        type(chempeslib_status_t)      :: status
        call wire_receive_message(file_descriptor, message, status)
        call require(.not. status%failed(), status%message)
    end function receive_message

    !> @brief Read a standard XYZ geometry without changing its atom order.
    subroutine read_xyz( path, symbols, coordinates )
        character(len=*), intent(in)               :: path
        character(len=8), allocatable, intent(out) :: symbols(:)
        real(real64), allocatable, intent(out)     :: coordinates(:,:)
        character(len=1024)                        :: comment
        integer                                    :: atom_count, atom_index, file_unit, status
        open(newunit=file_unit, file=path, status="old", action="read", iostat=status)
        call require(status == 0, "could not open XYZ geometry")
        read(file_unit, *, iostat=status) atom_count
        call require(status == 0 .and. atom_count > 0, "XYZ atom count is invalid")
        read(file_unit, "(a)", iostat=status) comment
        call require(status == 0, "XYZ comment line is missing")
        allocate(symbols(atom_count), coordinates(atom_count,3))
        do atom_index = 1, atom_count
            read(file_unit, *, iostat=status) symbols(atom_index), coordinates(atom_index,:)
            call require(status == 0, "XYZ atom row is invalid")
        enddo
        close(file_unit)
    end subroutine read_xyz

    !> @brief Verify handshake status, protocol identity, surface, and atom order.
    subroutine verify_metadata( response, system_name, surface_name, symbols )
        character(len=*), intent(in)  :: response, system_name, surface_name
        character(len=*), intent(in)  :: symbols(:)
        character(len=:), allocatable :: atom_fragment
        call require(index(response, '"status":"ok"') > 0, "provider rejected protocol handshake")
        call require(index(response, '"protocol":"chempeslib-pes"') > 0, "provider protocol is incompatible")
        call require(index(response, '"version":2') > 0, "provider protocol version is incompatible")
        call require(index(response, '"system_name":"'//trim(system_name)//'"') > 0, &
            "provider exposes a different chemical system")
        call require(index(response, '"surface_name":"'//trim(surface_name)//'"') > 0, &
            "provider exposes a different surface")
        atom_fragment = atom_symbols_json(symbols)
        call require(index(response, atom_fragment) > 0, "XYZ atom order does not match provider metadata")
    end subroutine verify_metadata

    !> @brief Construct the compact JSON atom-symbol fragment used in metadata.
    function atom_symbols_json( symbols ) result(fragment)
        character(len=*), intent(in)  :: symbols(:)
        character(len=:), allocatable :: fragment
        integer                       :: atom_index
        fragment = '"atom_symbols":['
        do atom_index = 1, size(symbols)
            if( atom_index > 1 ) fragment = fragment//','
            fragment = fragment//'"'//trim(symbols(atom_index))//'"'
        enddo
        fragment = fragment//']'
    end function atom_symbols_json

    !> @brief Extract a nonnegative JSON integer associated with a named key.
    function extract_integer( document, key ) result(value)
        character(len=*), intent(in) :: document, key
        integer                      :: value
        integer                      :: digit_end, digit_start, status
        digit_start = index(document, '"'//trim(key)//'":')
        call require(digit_start > 0, "required integer is absent from response")
        digit_start = digit_start+len_trim(key)+3
        digit_end   = digit_start
        do while( digit_end <= len(document) )
            if( document(digit_end:digit_end) < '0' .or. document(digit_end:digit_end) > '9' ) exit
            digit_end = digit_end+1
        enddo
        call require(digit_end > digit_start, "required integer is malformed")
        read(document(digit_start:digit_end-1), *, iostat=status) value
        call require(status == 0, "required integer is malformed")
    end function extract_integer

    !> @brief Return whether a compact JSON document assigns true to a key.
    logical function has_json_true( document, key )
        character(len=*), intent(in) :: document, key
        has_json_true = index(document, '"'//trim(key)//'":true') > 0
    end function has_json_true

    !> @brief Send one PES evaluation request and validate its response identifier.
    subroutine evaluate_geometry( file_descriptor, coordinates, representation, coupling, request_id, response )
        integer(c_int), intent(in)                 :: file_descriptor
        real(real64), intent(in)                   :: coordinates(:,:)
        character(len=*), intent(in)               :: representation
        logical, intent(in)                        :: coupling
        integer, intent(inout)                     :: request_id
        character(len=:), allocatable, intent(out) :: response
        character(len=:), allocatable              :: message
        character(len=32)                          :: identifier
        message = evaluation_json(coordinates, representation, coupling, request_id)
        call send_message(file_descriptor, message)
        response = receive_message(file_descriptor)
        call require(index(response, '"status":"ok"') > 0, "remote PES evaluation failed: "//response)
        write(identifier, '(i0)') request_id
        call require(index(response, '"request_id":'//trim(identifier)) > 0, &
            "provider returned the wrong request identifier")
        request_id = request_id+1
    end subroutine evaluate_geometry

    !> @brief Construct one compact PES evaluation request in native-protocol JSON.
    function evaluation_json( coordinates, representation, coupling, request_id ) result(message)
        real(real64), intent(in)      :: coordinates(:,:)
        character(len=*), intent(in)  :: representation
        logical, intent(in)           :: coupling
        integer, intent(in)           :: request_id
        character(len=:), allocatable :: message
        real(real64), allocatable     :: flat_coordinates(:)
        character(len=:), allocatable :: encoded
        character(len=32)             :: atom_count, identifier
        integer                       :: atom_index, direction, flat_index
        allocate(flat_coordinates(size(coordinates)))
        flat_index = 0
        do atom_index = 1, size(coordinates, 1)
            do direction = 1, 3
                flat_index                   = flat_index+1
                flat_coordinates(flat_index) = coordinates(atom_index,direction)
            enddo
        enddo
        encoded = encode_real_array(flat_coordinates)
        write(atom_count, '(i0)') size(coordinates, 1)
        write(identifier, '(i0)') request_id
        message = '{"coordinates":{"byte_order":"big","data":"'//encoded// &
            & '","dtype":"float64","encoding":"base64","shape":['//trim(atom_count)//',3]},'// &
            & '"operation":"evaluate","request":{"gradient":true,"nonadiabatic_coupling":'// logical_json(coupling)// &
            & ',"representation":"'//trim(representation)//'"},'// '"request_id":'//trim(identifier)//'}'
    end function evaluation_json

    !> @brief Return the JSON spelling of a Fortran logical value.
    pure function logical_json( value ) result(text)
        logical, intent(in)           :: value
        character(len=:), allocatable :: text
        if( value )then
            text = "true"
        else
            text = "false"
        endif
    end function logical_json

    !> @brief Encode C-order binary64 values through the reusable wire layer.
    function encode_real_array( values ) result(encoded)
        real(real64), intent(in)      :: values(:)
        character(len=:), allocatable :: encoded
        encoded = wire_encode_real64_array(values)
    end function encode_real_array

    !> @brief Decode one optional protocol array into C-order binary64 values.
    subroutine decode_real_array( document, key, values, present )
        character(len=*), intent(in)           :: document, key
        real(real64), allocatable, intent(out) :: values(:)
        logical, intent(out)                   :: present
        character(len=:), allocatable          :: encoded
        type(chempeslib_status_t)               :: status
        integer :: data_end, data_start, key_start
        key_start = index(document, '"'//trim(key)//'":')
        call require(key_start > 0, "result array key is absent: "//trim(key))
        data_start = key_start+len_trim(key)+3
        if( document(data_start:data_start+3) == "null" )then
            present = .false.
            allocate(values(0))
            return
        endif
        data_start = index(document(key_start:), '"data":"')
        call require(data_start > 0, "result array data is absent: "//trim(key))
        data_start = key_start+data_start+7
        data_end   = index(document(data_start:), '"')
        call require(data_end > 0, "result array base64 is unterminated")
        data_end = data_start+data_end-2
        encoded  = document(data_start:data_end)
        call wire_decode_real64_array(encoded, values, status)
        call require(.not. status%failed(), status%message)
        present = .true.
    end subroutine decode_real_array

    !> @brief Evaluate displaced gradients and assemble symmetric Cartesian Hessians.
    subroutine numerical_hessian( file_descriptor, coordinates, representation, state_count, &
            step_bohr, request_id, hessian )
        integer(c_int), intent(in)             :: file_descriptor
        real(real64), intent(in)               :: coordinates(:,:)
        character(len=*), intent(in)           :: representation
        integer, intent(in)                    :: state_count
        real(real64), intent(in)               :: step_bohr
        integer, intent(inout)                 :: request_id
        real(real64), allocatable, intent(out) :: hessian(:,:,:)
        real(real64), allocatable              :: displaced(:,:), minus_gradient(:), plus_gradient(:)
        character(len=:), allocatable          :: response
        character(len=32)                      :: gradient_key
        integer                                :: atom_index, block, coordinate_count, direction, &
            displacement, gradient_index, block_count
        logical :: present
        call require(step_bohr > 0.0_real64, "Hessian step must be positive")
        coordinate_count = size(coordinates)
        if( trim(representation) == "adiabatic" )then
            block_count  = state_count
            gradient_key = "gradient"
        else
            block_count  = state_count*state_count
            gradient_key = "diabatic_gradient"
        endif
        allocate(hessian(block_count,coordinate_count,coordinate_count), displaced(size(coordinates, 1),3))
        do displacement = 1, coordinate_count
            atom_index                      = (displacement-1)/3+1
            direction                       = mod(displacement-1, 3)+1
            displaced                       = coordinates
            displaced(atom_index,direction) = displaced(atom_index,direction)+step_bohr
            call evaluate_geometry(file_descriptor, displaced, representation, .false., request_id, response)
            call decode_real_array(response, trim(gradient_key), plus_gradient, present)
            call require(present .and. size(plus_gradient) == block_count*coordinate_count, &
                "positive displacement returned an invalid gradient")
            displaced(atom_index,direction) = displaced(atom_index,direction)-2.0_real64*step_bohr
            call evaluate_geometry(file_descriptor, displaced, representation, .false., request_id, response)
            call decode_real_array(response, trim(gradient_key), minus_gradient, present)
            call require(present .and. size(minus_gradient) == block_count*coordinate_count, &
                "negative displacement returned an invalid gradient")
            do block = 1, block_count
                do gradient_index = 1, coordinate_count
                    hessian(block,gradient_index,displacement) = (plus_gradient((block-1)*coordinate_count+ &
                        & gradient_index)- minus_gradient((block-1)*coordinate_count+gradient_index))/(2.0_real64* &
                        & step_bohr)
                enddo
            enddo
        enddo
        do block = 1, block_count
            hessian(block,:,:) = 0.5_real64*(hessian(block,:,:)+transpose(hessian(block,:,:)))
        enddo
    end subroutine numerical_hessian

    !> @brief Stop with a diagnostic when a standalone-client invariant fails.
    subroutine require( condition, message )
        logical, intent(in)          :: condition
        character(len=*), intent(in) :: message
        if( .not. condition )then
            write(error_unit, '(a)') "CHEMPESLIB socket client: "//trim(message)
            error stop 1
        endif
    end subroutine require
end module chempeslib_socket_client_support
