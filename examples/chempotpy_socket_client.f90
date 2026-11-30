!> @brief Demonstrate a standalone Fortran client for the CHEMPOTPY PES socket protocol.
module chempotpy_socket_example_support
    use, intrinsic :: iso_c_binding,   only: c_char, c_int, c_int16_t, c_int32_t, c_intptr_t, &
        c_loc, c_ptr, c_size_t, c_signed_char, c_sizeof
    use, intrinsic :: iso_fortran_env, only: error_unit, int8, int64, real64
    implicit none
    private
    integer(c_int), parameter   :: AF_INET           = 2_c_int
    integer(c_int), parameter   :: SOCK_STREAM       = 1_c_int
    integer(int64), parameter   :: MAX_MESSAGE_BYTES = 64_int64*1024_int64*1024_int64
    character(len=*), parameter :: BASE64_TABLE      = &
        "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"
    type, bind(c) :: sockaddr_in_linux
        integer(c_int16_t)     :: sin_family
        integer(c_int16_t)     :: sin_port
        integer(c_int32_t)     :: sin_addr
        integer(c_signed_char) :: sin_zero(8)
    end type sockaddr_in_linux
    type, bind(c) :: sockaddr_in_darwin
        integer(c_signed_char) :: sin_len
        integer(c_signed_char) :: sin_family
        integer(c_int16_t)     :: sin_port
        integer(c_int32_t)     :: sin_addr
        integer(c_signed_char) :: sin_zero(8)
    end type sockaddr_in_darwin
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
    interface
        !> @brief Create a POSIX socket and return its file descriptor.
        function c_socket( domain, socket_type, protocol ) bind(c, name="socket") result(file_descriptor)
            import :: c_int
            integer(c_int), value :: domain, socket_type, protocol
            integer(c_int)        :: file_descriptor
        end function c_socket

        !> @brief Connect a POSIX socket descriptor to a network address.
        function c_connect( file_descriptor, address, address_length ) bind(c, name="connect") result(status)
            import :: c_int, c_ptr
            integer(c_int), value :: file_descriptor
            type(c_ptr), value    :: address
            integer(c_int), value :: address_length
            integer(c_int)        :: status
        end function c_connect

        !> @brief Convert numeric IPv4 text to its network representation.
        function c_inet_pton( family, source, destination ) bind(c, name="inet_pton") result(status)
            import :: c_int, c_ptr
            integer(c_int), value :: family
            type(c_ptr), value    :: source, destination
            integer(c_int)        :: status
        end function c_inet_pton

        !> @brief Convert a 16-bit port from host to network byte order.
        function c_htons( host_value ) bind(c, name="htons") result(network_value)
            import :: c_int16_t
            integer(c_int16_t), value :: host_value
            integer(c_int16_t)        :: network_value
        end function c_htons

        !> @brief Send bytes through a connected POSIX socket.
        function c_send( file_descriptor, buffer, byte_count, flags ) bind(c, name="send") result(sent)
            import :: c_int, c_intptr_t, c_ptr, c_size_t
            integer(c_int), value    :: file_descriptor, flags
            type(c_ptr), value       :: buffer
            integer(c_size_t), value :: byte_count
            integer(c_intptr_t)      :: sent
        end function c_send

        !> @brief Receive bytes from a connected POSIX socket.
        function c_recv( file_descriptor, buffer, byte_count, flags ) bind(c, name="recv") result(received)
            import :: c_int, c_intptr_t, c_ptr, c_size_t
            integer(c_int), value    :: file_descriptor, flags
            type(c_ptr), value       :: buffer
            integer(c_size_t), value :: byte_count
            integer(c_intptr_t)      :: received
        end function c_recv

        !> @brief Close a POSIX file descriptor.
        function c_close( file_descriptor ) bind(c, name="close") result(status)
            import :: c_int
            integer(c_int), value :: file_descriptor
            integer(c_int)        :: status
        end function c_close
    end interface

    contains

    !> @brief Open an IPv4 TCP connection on Linux or macOS.
    function connect_tcp( host, port ) result(file_descriptor)
        character(len=*), intent(in)                :: host
        integer, intent(in)                         :: port
        integer(c_int)                              :: file_descriptor
        character(kind=c_char), allocatable, target :: c_host(:)
        type(sockaddr_in_linux), target              :: linux_address
        type(sockaddr_in_darwin), target             :: darwin_address
        integer                                      :: character_index
        integer(c_int)                               :: status
        call require(port > 0 .and. port <= 65535, "TCP port must be between 1 and 65535")
        allocate(c_host(len_trim(host)+1))
        do character_index = 1, len_trim(host)
            c_host(character_index) = host(character_index:character_index)
        enddo
        c_host(size(c_host))     = c_null_character()
        linux_address%sin_family = int(AF_INET, c_int16_t)
        linux_address%sin_port   = c_htons(int(port, c_int16_t))
        linux_address%sin_addr   = 0_c_int32_t
        linux_address%sin_zero   = 0_c_signed_char
        status                   = c_inet_pton(AF_INET, c_loc(c_host(1)), c_loc(linux_address%sin_addr))
        call require(status == 1, "host must be a numeric IPv4 address")
        file_descriptor = c_socket(AF_INET, SOCK_STREAM, 0_c_int)
        call require(file_descriptor >= 0, "could not create TCP socket")
        status = c_connect(file_descriptor, c_loc(linux_address), int(c_sizeof(linux_address), c_int))
        if( status == 0 ) return
        status                    = c_close(file_descriptor)
        darwin_address%sin_len    = int(c_sizeof(darwin_address), c_signed_char)
        darwin_address%sin_family = int(AF_INET, c_signed_char)
        darwin_address%sin_port   = c_htons(int(port, c_int16_t))
        darwin_address%sin_addr   = 0_c_int32_t
        darwin_address%sin_zero   = 0_c_signed_char
        status                    = c_inet_pton(AF_INET, c_loc(c_host(1)), c_loc(darwin_address%sin_addr))
        call require(status == 1, "host must be a numeric IPv4 address")
        file_descriptor = c_socket(AF_INET, SOCK_STREAM, 0_c_int)
        call require(file_descriptor >= 0, "could not create TCP socket")
        status = c_connect(file_descriptor, c_loc(darwin_address), int(c_sizeof(darwin_address), c_int))
        if( status /= 0 )then
            status = c_close(file_descriptor)
            call require(.false., "could not connect to CHEMPOTPY provider")
        endif
    end function connect_tcp

    !> @brief Return the null byte used to terminate a C string.
    pure function c_null_character( ) result(value)
        character(kind=c_char) :: value
        value = achar(0, kind=c_char)
    end function c_null_character

    !> @brief Close an open POSIX socket descriptor.
    subroutine close_socket( file_descriptor )
        integer(c_int), intent(in) :: file_descriptor
        integer(c_int)             :: status
        status = c_close(file_descriptor)
    end subroutine close_socket

    !> @brief Send one length-prefixed UTF-8 JSON protocol message.
    subroutine send_message( file_descriptor, message )
        integer(c_int), intent(in)         :: file_descriptor
        character(len=*), intent(in)       :: message
        integer(int8), allocatable, target :: header(:), payload(:)
        integer(int64)                     :: message_size
        integer                            :: byte_index
        message_size = len(message, kind=int64)
        call require(message_size <= MAX_MESSAGE_BYTES, "outgoing message exceeds protocol limit")
        allocate(header(8), payload(message_size))
        do byte_index = 1, 8
            header(byte_index) = signed_byte(int(iand(shiftr(message_size, 8*(8-byte_index)), 255_int64)))
        enddo
        do byte_index = 1, int(message_size)
            payload(byte_index) = signed_byte(iachar(message(byte_index:byte_index)))
        enddo
        call send_all(file_descriptor, header)
        call send_all(file_descriptor, payload)
    end subroutine send_message

    !> @brief Receive one length-prefixed UTF-8 JSON protocol message.
    function receive_message( file_descriptor ) result(message)
        integer(c_int), intent(in)         :: file_descriptor
        character(len=:), allocatable      :: message
        integer(int8), allocatable, target :: header(:), payload(:)
        integer(int64)                     :: message_size
        integer                            :: byte_index
        allocate(header(8))
        call receive_all(file_descriptor, header)
        message_size = 0_int64
        do byte_index = 1, 8
            message_size = ior(shiftl(message_size, 8), int(unsigned_byte(header(byte_index)), int64))
        enddo
        call require(message_size >= 0 .and. message_size <= MAX_MESSAGE_BYTES, &
            "incoming message exceeds protocol limit")
        allocate(payload(message_size))
        call receive_all(file_descriptor, payload)
        allocate(character(len=message_size) :: message)
        do byte_index = 1, int(message_size)
            message(byte_index:byte_index) = achar(unsigned_byte(payload(byte_index)))
        enddo
    end function receive_message

    !> @brief Send every byte in a buffer even when POSIX send is partial.
    subroutine send_all( file_descriptor, bytes )
        integer(c_int), intent(in)        :: file_descriptor
        integer(int8), intent(in), target :: bytes(:)
        integer(c_intptr_t)               :: sent
        integer                           :: offset
        offset = 1
        do while( offset <= size(bytes) )
            sent = c_send(file_descriptor, c_loc(bytes(offset)), int(size(bytes)-offset+1, c_size_t), 0_c_int)
            call require(sent > 0, "socket closed while sending a message")
            offset = offset+int(sent)
        enddo
    end subroutine send_all

    !> @brief Receive exactly the requested number of bytes from a socket.
    subroutine receive_all( file_descriptor, bytes )
        integer(c_int), intent(in)         :: file_descriptor
        integer(int8), intent(out), target :: bytes(:)
        integer(c_intptr_t)                :: received
        integer                            :: offset
        offset = 1
        do while( offset <= size(bytes) )
            received = c_recv(file_descriptor, c_loc(bytes(offset)), int(size(bytes)-offset+1, c_size_t), 0_c_int)
            call require(received > 0, "socket closed while receiving a message")
            offset = offset+int(received)
        enddo
    end subroutine receive_all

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
        call require(index(response, '"protocol":"chempotpy-pes"') > 0, "provider protocol is incompatible")
        call require(index(response, '"version":1') > 0, "provider protocol version is incompatible")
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

    !> @brief Construct one compact PES evaluation request in protocol-version-1 JSON.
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

    !> @brief Encode working binary64 values as big-endian base64 bytes.
    function encode_real_array( values ) result(encoded)
        real(real64), intent(in)      :: values(:)
        character(len=:), allocatable :: encoded
        integer(int8), allocatable    :: bytes(:)
        integer(int64)                :: bits
        integer                       :: byte_index, value_index
        allocate(bytes(8*size(values)))
        do value_index = 1, size(values)
            bits = transfer(values(value_index), bits)
            do byte_index = 1, 8
                bytes(8*(value_index-1)+byte_index) = signed_byte( int(iand(shiftr(bits, 8*(8-byte_index)), 255_int64)))
            enddo
        enddo
        encoded = encode_base64(bytes)
    end function encode_real_array

    !> @brief Encode an arbitrary byte vector with RFC 4648 base64.
    function encode_base64( bytes ) result(encoded)
        integer(int8), intent(in)     :: bytes(:)
        character(len=:), allocatable :: encoded
        integer                       :: byte_index, output_index, first, second, third
        allocate(character(len=4*((size(bytes)+2)/3)) :: encoded)
        output_index = 1
        do byte_index = 1, size(bytes), 3
            first  = unsigned_byte(bytes(byte_index))
            second = 0
            third  = 0
            if( byte_index+1 <= size(bytes) ) second = unsigned_byte(bytes(byte_index+1))
            if( byte_index+2 <= size(bytes) ) third = unsigned_byte(bytes(byte_index+2))
            encoded(output_index:output_index) = BASE64_TABLE(shiftr(first, 2)+1:shiftr(first, 2)+1)
            encoded(output_index+1:output_index+1) = BASE64_TABLE( iand(shiftl(first, 4), 63)+shiftr(second, 4)+ &
                & 1:iand(shiftl(first, 4), 63)+shiftr(second, 4)+1)
            if( byte_index+1 <= size(bytes) )then
                encoded(output_index+2:output_index+2) = BASE64_TABLE( iand(shiftl(second, 2), 63)+shiftr(third, 6)+ &
                    & 1:iand(shiftl(second, 2), 63)+shiftr(third, 6)+1)
            else
                encoded(output_index+2:output_index+2) = '='
            endif
            if( byte_index+2 <= size(bytes) )then
                encoded(output_index+3:output_index+3) = BASE64_TABLE(iand(third, 63)+1:iand(third, 63)+1)
            else
                encoded(output_index+3:output_index+3) = '='
            endif
            output_index = output_index+4
        enddo
    end function encode_base64

    !> @brief Decode one optional protocol array into C-order binary64 values.
    subroutine decode_real_array( document, key, values, present )
        character(len=*), intent(in)           :: document, key
        real(real64), allocatable, intent(out) :: values(:)
        logical, intent(out)                   :: present
        character(len=:), allocatable          :: encoded
        integer(int8), allocatable             :: bytes(:)
        integer(int64)                         :: bits
        integer                                :: byte_index, data_end, data_start, key_start, value_index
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
        bytes    = decode_base64(encoded)
        call require(mod(size(bytes), 8) == 0, "result array does not contain binary64 values")
        allocate(values(size(bytes)/8))
        do value_index = 1, size(values)
            bits = 0_int64
            do byte_index = 1, 8
                bits = ior(shiftl(bits, 8), int(unsigned_byte(bytes(8*(value_index-1)+byte_index)), int64))
            enddo
            values(value_index) = transfer(bits, values(value_index))
        enddo
        present = .true.
    end subroutine decode_real_array

    !> @brief Decode an RFC 4648 base64 string into bytes.
    function decode_base64( encoded ) result(bytes)
        character(len=*), intent(in) :: encoded
        integer(int8), allocatable   :: bytes(:)
        integer                      :: byte_count, input_index, output_index, padding
        integer                      :: sextet(4), triple(3)
        call require(mod(len(encoded), 4) == 0, "result array base64 length is invalid")
        padding = 0
        if( len(encoded) > 0 .and. encoded(len(encoded):len(encoded)) == '=' ) padding = padding+1
        if( len(encoded) > 1 .and. encoded(len(encoded)-1:len(encoded)-1) == '=' ) padding = padding+1
        byte_count = 3*(len(encoded)/4)-padding
        allocate(bytes(byte_count))
        output_index = 1
        do input_index = 1, len(encoded), 4
            sextet(1) = base64_value(encoded(input_index:input_index))
            sextet(2) = base64_value(encoded(input_index+1:input_index+1))
            sextet(3) = base64_value(encoded(input_index+2:input_index+2))
            sextet(4) = base64_value(encoded(input_index+3:input_index+3))
            triple(1) = shiftl(sextet(1), 2)+shiftr(sextet(2), 4)
            triple(2) = iand(shiftl(sextet(2), 4), 255)+shiftr(sextet(3), 2)
            triple(3) = iand(shiftl(sextet(3), 6), 255)+sextet(4)
            if( output_index <= byte_count ) bytes(output_index) = signed_byte(triple(1))
            if( output_index+1 <= byte_count ) bytes(output_index+1) = signed_byte(triple(2))
            if( output_index+2 <= byte_count ) bytes(output_index+2) = signed_byte(triple(3))
            output_index = output_index+3
        enddo
    end function decode_base64

    !> @brief Convert one base64 character to its six-bit value.
    function base64_value( character_value ) result(value)
        character(len=1), intent(in) :: character_value
        integer                      :: value
        if( character_value == '=' )then
            value = 0
        else
            value = index(BASE64_TABLE, character_value)-1
            call require(value >= 0, "result array contains invalid base64")
        endif
    end function base64_value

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
        logical                                :: present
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

    !> @brief Convert an unsigned byte value to its signed storage representation.
    pure function signed_byte( value ) result(byte)
        integer, intent(in) :: value
        integer(int8)       :: byte
        if( value > 127 )then
            byte = int(value-256, int8)
        else
            byte = int(value, int8)
        endif
    end function signed_byte

    !> @brief Convert a signed stored byte to an integer from zero through 255.
    pure function unsigned_byte( byte ) result(value)
        integer(int8), intent(in) :: byte
        integer                   :: value
        value = int(byte)
        if( value < 0 ) value = value+256
    end function unsigned_byte

    !> @brief Stop with a diagnostic when a standalone-client invariant fails.
    subroutine require( condition, message )
        logical, intent(in)          :: condition
        character(len=*), intent(in) :: message
        if( .not. condition )then
            write(error_unit, '(a)') "CHEMPOTPY socket client: "//trim(message)
            error stop 1
        endif
    end subroutine require
end module chempotpy_socket_example_support

!> @brief Request energies, gradients, Hessians, and electronic couplings over TCP.
program chempotpy_socket_client
    use, intrinsic :: iso_c_binding,      only: c_int
    use, intrinsic :: iso_fortran_env,    only: real64
    use chempotpy_socket_example_support, only: close_socket, connect_tcp, decode_real_array, &
        evaluate_geometry, extract_integer, has_json_true, numerical_hessian, read_xyz, &
        receive_message, require, send_message, verify_metadata
    implicit none
    real(real64), parameter         :: ANGSTROM_TO_BOHR = 1.0_real64/0.529177210544_real64
    character(len=256)              :: argument, geometry_path, host, representation, &
        surface_name, system_name, units
    character(len=8), allocatable   :: symbols(:)
    character(len=:), allocatable   :: response
    real(real64), allocatable       :: coordinates(:,:), energy(:), gradient(:), hessian(:,:,:), &
        matrix(:), coupling(:)
    real(real64)                     :: hessian_step
    integer(c_int)                   :: file_descriptor
    integer                          :: argument_count, port, request_id, state_count
    logical                          :: coupling_available, diabatic_available, present
    argument_count = command_argument_count()
    if( argument_count < 3 )then
        write(*, '(a)') "Usage: chempotpy_socket_client SYSTEM SURFACE GEOMETRY.xyz "// &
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
    if( trim(units) == "angstrom" ) coordinates = coordinates*ANGSTROM_TO_BOHR
    file_descriptor = connect_tcp(trim(host), port)
    call send_message(file_descriptor, &
        '{"operation":"hello","protocol":"chempotpy-pes","version":1}')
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
        logical, intent(in)                   :: has_coupling
        integer                               :: atom, block, coordinate, coordinate_count, &
            direction, first_state, second_state
        coordinate_count = 3*size(atom_symbols)
        write(*, '(a)') "CHEMPOTPY socket evaluation"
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
                        second_derivative(block,coordinate,direction)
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
end program chempotpy_socket_client
