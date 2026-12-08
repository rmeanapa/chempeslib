!> @brief Serve a native Fortran PES provider through ChemPESLib protocol version 2.
module chempeslib_socket_server
    use chempeslib_contract, only: pes_metadata_t, pes_request_t, pes_result_t, &
        representation_adiabatic, representation_diabatic
    use chempeslib_kinds,             only: wp
    use chempeslib_provider_registry, only: pes_provider_t
    use chempeslib_socket_wire,       only: accept_tcp, close_socket, decode_real64_array, &
        encode_real64_array, listen_tcp, receive_message, send_message
    use chempeslib_status,             only: chempeslib_status_t, status_invalid_input
    use, intrinsic :: iso_c_binding,   only: c_int
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none
    private
    character(len=*), parameter :: protocol_name    = 'chempeslib-pes'
    integer, parameter          :: protocol_version = 2
    public :: serve_native_provider

    contains

    !> @brief Listen for serial TCP clients and serve one configured native PES.
    subroutine serve_native_provider( provider, host, port, status, maximum_clients )
        type(pes_provider_t), intent(in)             :: provider
        character(len=*), intent(in) :: host
        integer, intent(in)          :: port
        type(chempeslib_status_t), intent(inout)      :: status
        integer, optional, intent(in) :: maximum_clients
        integer(c_int)                :: client_descriptor, listener_descriptor
        integer                       :: client_count, client_limit
        if( status%failed() ) return
        if( .not. provider%ready() )then
            call status%set(status_invalid_input, 'native socket provider is not bound')
            return
        endif
        client_limit = huge(client_limit)
        if( present(maximum_clients) ) client_limit = maximum_clients
        if( client_limit < 1 )then
            call status%set(status_invalid_input, 'maximum_clients must be positive')
            return
        endif
        call listen_tcp(host, port, listener_descriptor, status)
        if( status%failed() ) return
        client_count = 0
        do while( client_count < client_limit )
            call accept_tcp(listener_descriptor, client_descriptor, status)
            if( status%failed() ) exit
            call serve_connection(client_descriptor, provider, status)
            call close_socket(client_descriptor)
            if( status%failed() ) exit
            client_count = client_count+1
        enddo
        call close_socket(listener_descriptor)
    end subroutine serve_native_provider

    !> @brief Serve handshake, evaluations, and closure for one connected client.
    subroutine serve_connection( file_descriptor, provider, status )
        integer(c_int), intent(in) :: file_descriptor
        type(pes_provider_t), intent(in)            :: provider
        type(chempeslib_status_t), intent(inout)     :: status
        character(len=:), allocatable :: message, operation
        type(pes_metadata_t)                        :: metadata
        type(pes_request_t)                         :: request
        type(pes_result_t)                          :: result
        real(wp), allocatable :: coordinates(:,:)
        integer               :: request_id, requested_version
        logical               :: finished
        metadata = provider%metadata()
        call receive_message(file_descriptor, message, status)
        if( status%failed() ) return
        operation = json_string(message, 'operation', status)
        if( status%failed() ) return
        requested_version = json_integer(message, 'version', status)
        if( status%failed() ) return
        if( operation /= 'hello' .or. index(message, '"protocol":"'//protocol_name//'"') == 0 .or. &
            requested_version /= protocol_version )then
        call status%set(status_invalid_input, 'incompatible CHEMPESLIB protocol handshake')
        call send_error(file_descriptor, 0, status)
        return
        endif
        call send_message(file_descriptor, metadata_message(metadata), status)
        if( status%failed() ) return
        finished = .false.
        do while( .not. finished )
            call receive_message(file_descriptor, message, status)
            if( status%failed() ) return
            operation = json_string(message, 'operation', status)
            if( status%failed() )then
                call send_error(file_descriptor, 0, status)
                return
            endif
            select case( operation )
            case( 'close' )
                call send_message(file_descriptor, '{"status":"ok"}', status)
                finished = .true.
            case( 'evaluate' )
                request_id = json_integer(message, 'request_id', status)
                if( status%failed() )then
                    call send_error(file_descriptor, 0, status)
                    return
                endif
                call decode_request(message, metadata, coordinates, request, status)
                if( .not. status%failed() ) call provider%evaluate(coordinates, request, result, status)
                if( status%failed() )then
                    call send_error(file_descriptor, request_id, status)
                    return
                endif
                call send_message(file_descriptor, result_message(request_id, result), status)
                call result%clear()
            case default
                call status%set(status_invalid_input, 'unknown CHEMPESLIB socket operation')
                call send_error(file_descriptor, 0, status)
                return
            end select
        enddo
    end subroutine serve_connection

    !> @brief Decode coordinates and requested outputs from one evaluation message.
    subroutine decode_request( message, metadata, coordinates, request, status )
        character(len=*), intent(in) :: message
        type(pes_metadata_t), intent(in)             :: metadata
        real(wp), allocatable, intent(out) :: coordinates(:,:)
        type(pes_request_t), intent(out)             :: request
        type(chempeslib_status_t), intent(inout)      :: status
        real(real64), allocatable     :: flat_coordinates(:)
        character(len=:), allocatable :: encoded, representation
        integer                       :: atom, direction, flat_index
        representation = json_string(message, 'representation', status)
        encoded        = json_string(message, 'data', status)
        if( status%failed() ) return
        select case( representation )
        case( 'adiabatic' )
            request%representation = representation_adiabatic
        case( 'diabatic' )
            request%representation = representation_diabatic
        case default
            call status%set(status_invalid_input, 'unknown electronic representation')
            return
        end select
        request%gradient              = json_logical(message, 'gradient', status)
        request%nonadiabatic_coupling = json_logical(message, 'nonadiabatic_coupling', status)
        call decode_real64_array(encoded, flat_coordinates, status)
        if( status%failed() ) return
        if( size(flat_coordinates) /= 3*metadata%atom_count() )then
            call status%set(status_invalid_input, 'coordinate array has the wrong size')
            return
        endif
        allocate(coordinates(metadata%atom_count(),3))
        flat_index = 0
        do atom = 1, metadata%atom_count()
            do direction = 1, 3
                flat_index                  = flat_index+1
                coordinates(atom,direction) = real(flat_coordinates(flat_index), wp)
            enddo
        enddo
    end subroutine decode_request

    !> @brief Construct the version-2 handshake response for one PES.
    function metadata_message( metadata ) result(message)
        type(pes_metadata_t), intent(in) :: metadata
        character(len=:), allocatable :: message
        character(len=:), allocatable :: symbols
        integer                       :: atom
        symbols = '['
        do atom = 1, metadata%atom_count()
            if( atom > 1 ) symbols = symbols//','
            symbols = symbols//'"'//trim(metadata%atom_symbols(atom))//'"'
        enddo
        symbols = symbols//']'
        message = '{"metadata":{"atom_symbols":'//symbols//',"capabilities":{'// '"diabatic_gradient":'// &
            & json_logical_text(metadata%capabilities%diabatic_gradient)//','// '"diabatic_matrix":'// &
            & json_logical_text(metadata%capabilities%diabatic_matrix)//','// '"gradient":'// &
            & json_logical_text(metadata%capabilities%gradient)//','// '"nonadiabatic_coupling":'// &
            & json_logical_text(metadata%capabilities%nonadiabatic_coupling)//'},'// '"state_count":'// &
            & integer_text(metadata%state_count)//',"surface_name":"'//trim(metadata%surface_name)//'",'// &
            & '"system_name":"'// trim(metadata%system_name)//'"},"protocol":"'//protocol_name// &
            & '","status":"ok","units":{"coordinates":"bohr","energy":"hartree",'// &
            & '"gradient":"hartree/bohr","nonadiabatic_coupling":"1/bohr"},"version":'// &
            & integer_text(protocol_version)//'}'
    end function metadata_message

    !> @brief Construct a successful protocol response from a validated PES result.
    function result_message( request_id, result ) result(message)
        integer, intent(in) :: request_id
        type(pes_result_t), intent(in) :: result
        character(len=:), allocatable :: message
        message = '{"request_id":'//integer_text(request_id)//',"result":{'// '"diabatic_gradient":'// &
            & diabatic_gradient_json(result)//','// '"diabatic_matrix":'//diabatic_matrix_json(result)//','// &
            & '"energy":'//energy_json(result)//','// '"gradient":'//gradient_json(result)//','// &
            & '"nonadiabatic_coupling":'//coupling_json(result)//'},"status":"ok"}'
    end function result_message

    !> @brief Encode an optional adiabatic energy array.
    function energy_json( result ) result(document)
        type(pes_result_t), intent(in) :: result
        character(len=:), allocatable :: document
        real(real64), allocatable     :: values(:)
        if( .not. allocated(result%energy) )then
            document = 'null'
            return
        endif
        values   = real(result%energy, real64)
        document = array_json(values, '['//integer_text(size(result%energy))//']')
    end function energy_json

    !> @brief Encode an optional adiabatic gradient in protocol index order.
    function gradient_json( result ) result(document)
        type(pes_result_t), intent(in) :: result
        character(len=:), allocatable :: document
        real(real64), allocatable     :: values(:)
        integer                       :: atom, direction, flat_index, state
        if( .not. allocated(result%gradient) )then
            document = 'null'
            return
        endif
        allocate(values(size(result%gradient)))
        flat_index = 0
        do state = 1, size(result%gradient, 1)
            do atom = 1, size(result%gradient, 2)
                do direction = 1, 3
                    flat_index         = flat_index+1
                    values(flat_index) = real(result%gradient(state, atom, direction), real64)
                enddo
            enddo
        enddo
        document = array_json(values, '['//integer_text(size(result%gradient, 1))//','// &
            & integer_text(size(result%gradient, 2))//',3]')
    end function gradient_json

    !> @brief Encode an optional nonadiabatic coupling in protocol index order.
    function coupling_json( result ) result(document)
        type(pes_result_t), intent(in) :: result
        character(len=:), allocatable :: document
        real(real64), allocatable     :: values(:)
        integer                       :: atom, direction, first_state, flat_index, second_state
        if( .not. allocated(result%nonadiabatic_coupling) )then
            document = 'null'
            return
        endif
        allocate(values(size(result%nonadiabatic_coupling)))
        flat_index = 0
        do first_state = 1, size(result%nonadiabatic_coupling, 1)
            do second_state = 1, size(result%nonadiabatic_coupling, 2)
                do atom = 1, size(result%nonadiabatic_coupling, 3)
                    do direction = 1, 3
                        flat_index = flat_index+1
                        values(flat_index) = real( result%nonadiabatic_coupling(first_state, second_state, atom, &
                            & direction), real64)
                    enddo
                enddo
            enddo
        enddo
        document = array_json(values, '['//integer_text(size(result%nonadiabatic_coupling, 1))//','// &
            & integer_text(size(result%nonadiabatic_coupling, 2))//','// &
            & integer_text(size(result%nonadiabatic_coupling, 3))//',3]')
    end function coupling_json

    !> @brief Encode an optional diabatic matrix in protocol index order.
    function diabatic_matrix_json( result ) result(document)
        type(pes_result_t), intent(in) :: result
        character(len=:), allocatable :: document
        real(real64), allocatable     :: values(:)
        integer                       :: first_state, flat_index, second_state
        if( .not. allocated(result%diabatic_matrix) )then
            document = 'null'
            return
        endif
        allocate(values(size(result%diabatic_matrix)))
        flat_index = 0
        do first_state = 1, size(result%diabatic_matrix, 1)
            do second_state = 1, size(result%diabatic_matrix, 2)
                flat_index         = flat_index+1
                values(flat_index) = real(result%diabatic_matrix(first_state, second_state), real64)
            enddo
        enddo
        document = array_json(values, '['//integer_text(size(result%diabatic_matrix, 1))//','// &
            & integer_text(size(result%diabatic_matrix, 2))//']')
    end function diabatic_matrix_json

    !> @brief Encode an optional diabatic gradient in protocol index order.
    function diabatic_gradient_json( result ) result(document)
        type(pes_result_t), intent(in) :: result
        character(len=:), allocatable :: document
        real(real64), allocatable     :: values(:)
        integer                       :: atom, direction, first_state, flat_index, second_state
        if( .not. allocated(result%diabatic_gradient) )then
            document = 'null'
            return
        endif
        allocate(values(size(result%diabatic_gradient)))
        flat_index = 0
        do first_state = 1, size(result%diabatic_gradient, 1)
            do second_state = 1, size(result%diabatic_gradient, 2)
                do atom = 1, size(result%diabatic_gradient, 3)
                    do direction = 1, 3
                        flat_index = flat_index+1
                        values(flat_index) = real( result%diabatic_gradient(first_state, second_state, atom, &
                            & direction), real64)
                    enddo
                enddo
            enddo
        enddo
        document = array_json(values, '['//integer_text(size(result%diabatic_gradient, 1))//','// &
            & integer_text(size(result%diabatic_gradient, 2))//','// integer_text(size(result%diabatic_gradient, 3))// &
            & ',3]')
    end function diabatic_gradient_json

    !> @brief Construct one binary64 array payload for the native protocol.
    function array_json( values, shape_text ) result(document)
        real(real64), intent(in)      :: values(:)
        character(len=*), intent(in)  :: shape_text
        character(len=:), allocatable :: document
        document = '{"byte_order":"big","data":"'//encode_real64_array(values)// &
            & '","dtype":"float64","encoding":"base64","shape":'//shape_text//'}'
    end function array_json

    !> @brief Send a protocol error without allowing the source status to block transmission.
    subroutine send_error( file_descriptor, request_id, source_status )
        integer(c_int), intent(in) :: file_descriptor
        integer, intent(in)        :: request_id
        type(chempeslib_status_t), intent(in)    :: source_status
        type(chempeslib_status_t)                :: wire_status
        character(len=:), allocatable :: message
        message = '{"error_type":"FortranProviderError","message":"'// json_escape(trim(source_status%message))// &
            & '","request_id":'//integer_text(request_id)// ',"status":"error"}'
        call send_message(file_descriptor, message, wire_status)
    end subroutine send_error

    !> @brief Extract a string value from the protocol's compact JSON object.
    function json_string( document, key, status ) result(value)
        character(len=*), intent(in) :: document, key
        type(chempeslib_status_t), intent(inout)   :: status
        character(len=:), allocatable :: value
        integer                       :: finish, start
        start = index(document, '"'//trim(key)//'":"')
        if( start == 0 )then
            call status%set(status_invalid_input, 'required JSON string is absent')
            value = ''
            return
        endif
        start  = start+len_trim(key)+4
        finish = index(document(start:), '"')
        if( finish == 0 )then
            call status%set(status_invalid_input, 'required JSON string is unterminated')
            value = ''
            return
        endif
        value = document(start:start+finish-2)
    end function json_string

    !> @brief Extract a nonnegative integer from the protocol's compact JSON object.
    integer function json_integer( document, key, status )
        character(len=*), intent(in) :: document, key
        type(chempeslib_status_t), intent(inout)   :: status
        integer :: digit, finish, start
        json_integer = 0
        start        = index(document, '"'//trim(key)//'":')
        if( start == 0 )then
            call status%set(status_invalid_input, 'required JSON integer is absent')
            return
        endif
        start  = start+len_trim(key)+3
        finish = start
        do while( finish <= len(document) )
            if( document(finish:finish) < '0' .or. document(finish:finish) > '9' ) exit
            finish = finish+1
        enddo
        if( finish == start )then
            call status%set(status_invalid_input, 'required JSON integer is malformed')
            return
        endif
        do while( start < finish )
            digit = iachar(document(start:start))-iachar('0')
            if( json_integer > (huge(json_integer)-digit)/10 )then
                call status%set(status_invalid_input, 'required JSON integer exceeds the supported range')
                json_integer = 0
                return
            endif
            json_integer = 10*json_integer+digit
            start        = start+1
        enddo
    end function json_integer

    !> @brief Extract a logical value from the protocol's compact JSON object.
    logical function json_logical( document, key, status )
        character(len=*), intent(in) :: document, key
        type(chempeslib_status_t), intent(inout)   :: status
        integer :: start
        json_logical = .false.
        start        = index(document, '"'//trim(key)//'":')
        if( start == 0 )then
            call status%set(status_invalid_input, 'required JSON logical is absent')
            return
        endif
        start = start+len_trim(key)+3
        if( start+3 > len(document) )then
            call status%set(status_invalid_input, 'required JSON logical is malformed')
        elseif( document(start:start+3) == 'true' )then
            json_logical = .true.
        elseif( start+4 > len(document) )then
            call status%set(status_invalid_input, 'required JSON logical is malformed')
        elseif( document(start:start+4) /= 'false' )then
            call status%set(status_invalid_input, 'required JSON logical is malformed')
        endif
    end function json_logical

    !> @brief Return the compact JSON spelling of a logical value.
    pure function json_logical_text( value ) result(text)
        logical, intent(in)           :: value
        character(len=:), allocatable :: text
        if( value )then
            text = 'true'
        else
            text = 'false'
        endif
    end function json_logical_text

    !> @brief Escape characters used by protocol error strings.
    function json_escape( value ) result(escaped)
        character(len=*), intent(in)  :: value
        character(len=:), allocatable :: escaped
        integer                       :: character_index
        escaped = ''
        do character_index = 1, len_trim(value)
            select case( value(character_index:character_index) )
            case( '"' )
                escaped = escaped//'\"'
            case( '\' )
                escaped = escaped//'\\'
            case default
                escaped = escaped//value(character_index:character_index)
            end select
        enddo
    end function json_escape

    !> @brief Format one integer without leading spaces.
    function integer_text( value ) result(text)
        integer, intent(in)           :: value
        character(len=:), allocatable :: text
        character(len=32)             :: buffer
        integer                       :: digit, position, remaining
        logical                       :: negative
        if( value == 0 )then
            text = '0'
            return
        endif
        negative  = value < 0
        remaining = abs(value)
        position  = len(buffer)+1
        do while( remaining > 0 )
            digit                     = mod(remaining, 10)
            position                  = position-1
            buffer(position:position) = achar(iachar('0')+digit)
            remaining                 = remaining/10
        enddo
        text = buffer(position:)
        if( negative ) text = '-'//text
    end function integer_text
end module chempeslib_socket_server
