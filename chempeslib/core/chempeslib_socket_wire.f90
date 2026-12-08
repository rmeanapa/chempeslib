!> @brief Provide dependency-free POSIX TCP framing and binary64 array encoding.
module chempeslib_socket_wire
    use chempeslib_status,           only: chempeslib_status_t, status_internal_error, status_invalid_input
    use, intrinsic :: iso_c_binding, only: c_char, c_int, c_int16_t, c_int32_t, c_intptr_t, &
        c_loc, c_null_ptr, c_ptr, c_signed_char, c_size_t, c_sizeof
    use, intrinsic :: iso_fortran_env, only: int8, int64, real64
    implicit none
    private
    integer(c_int), parameter   :: af_inet           = 2_c_int
    integer(c_int), parameter   :: sock_stream       = 1_c_int
    integer(int64), parameter   :: max_message_bytes = 64_int64*1024_int64*1024_int64
    character(len=*), parameter :: base64_table      = &
        'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/'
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
    public :: accept_tcp
    public :: close_socket
    public :: connect_tcp
    public :: decode_real64_array
    public :: encode_real64_array
    public :: listen_tcp
    public :: receive_message
    public :: send_message
    interface
        !> @brief Create a POSIX socket and return its file descriptor.
        function c_socket( domain, socket_type, protocol ) bind(c, name='socket') result(file_descriptor)
            import :: c_int
            integer(c_int), value :: domain, socket_type, protocol
            integer(c_int)        :: file_descriptor
        end function c_socket

        !> @brief Bind a POSIX socket descriptor to a network address.
        function c_bind( file_descriptor, address, address_length ) bind(c, name='bind') result(code)
            import :: c_int, c_ptr
            integer(c_int), value :: file_descriptor
            type(c_ptr), value    :: address
            integer(c_int), value :: address_length
            integer(c_int)        :: code
        end function c_bind

        !> @brief Mark a bound POSIX socket as a connection listener.
        function c_listen( file_descriptor, backlog ) bind(c, name='listen') result(code)
            import :: c_int
            integer(c_int), value :: file_descriptor, backlog
            integer(c_int)        :: code
        end function c_listen

        !> @brief Accept one connection from a listening POSIX socket.
        function c_accept( file_descriptor, address, address_length ) bind(c, name='accept') result(client_descriptor)
            import :: c_int, c_ptr
            integer(c_int), value :: file_descriptor
            type(c_ptr), value    :: address, address_length
            integer(c_int) :: client_descriptor
        end function c_accept

        !> @brief Connect a POSIX socket descriptor to a network address.
        function c_connect( file_descriptor, address, address_length ) bind(c, name='connect') result(code)
            import :: c_int, c_ptr
            integer(c_int), value :: file_descriptor
            type(c_ptr), value    :: address
            integer(c_int), value :: address_length
            integer(c_int)        :: code
        end function c_connect

        !> @brief Convert numeric IPv4 text to its binary network representation.
        function c_inet_pton( family, source, destination ) bind(c, name='inet_pton') result(code)
            import :: c_int, c_ptr
            integer(c_int), value :: family
            type(c_ptr), value    :: source, destination
            integer(c_int) :: code
        end function c_inet_pton

        !> @brief Convert a 16-bit port from host to network byte order.
        function c_htons( host_value ) bind(c, name='htons') result(network_value)
            import :: c_int16_t
            integer(c_int16_t), value :: host_value
            integer(c_int16_t)        :: network_value
        end function c_htons

        !> @brief Send bytes through a connected POSIX socket.
        function c_send( file_descriptor, buffer, byte_count, flags ) bind(c, name='send') result(sent)
            import :: c_int, c_intptr_t, c_ptr, c_size_t
            integer(c_int), value :: file_descriptor, flags
            type(c_ptr), value       :: buffer
            integer(c_size_t), value :: byte_count
            integer(c_intptr_t)      :: sent
        end function c_send

        !> @brief Receive bytes from a connected POSIX socket.
        function c_recv( file_descriptor, buffer, byte_count, flags ) bind(c, name='recv') result(received)
            import :: c_int, c_intptr_t, c_ptr, c_size_t
            integer(c_int), value :: file_descriptor, flags
            type(c_ptr), value       :: buffer
            integer(c_size_t), value :: byte_count
            integer(c_intptr_t)      :: received
        end function c_recv

        !> @brief Close a POSIX file descriptor.
        function c_close( file_descriptor ) bind(c, name='close') result(code)
            import :: c_int
            integer(c_int), value :: file_descriptor
            integer(c_int)        :: code
        end function c_close
    end interface

    contains

    !> @brief Open an IPv4 TCP connection using a numeric host address.
    subroutine connect_tcp( host, port, file_descriptor, status )
        character(len=*), intent(in) :: host
        integer, intent(in)          :: port
        integer(c_int), intent(out)  :: file_descriptor
        type(chempeslib_status_t), intent(inout)    :: status
        character(kind=c_char), allocatable, target :: c_host(:)
        type(sockaddr_in_linux), target            :: linux_address
        type(sockaddr_in_darwin), target           :: darwin_address
        integer        :: character_index
        integer(c_int) :: code
        file_descriptor = -1_c_int
        if( status%failed() ) return
        call validate_endpoint(host, port, c_host, status)
        if( status%failed() ) return
        do character_index = 1, len_trim(host)
            c_host(character_index) = host(character_index:character_index)
        enddo
        call initialize_linux_address(c_host, port, linux_address, code)
        if( code == 1 )then
            file_descriptor = c_socket(af_inet, sock_stream, 0_c_int)
            if( file_descriptor >= 0 )then
                code = c_connect(file_descriptor, c_loc(linux_address), int(c_sizeof(linux_address), c_int))
                if( code == 0 ) return
                code = c_close(file_descriptor)
            endif
        endif
        call initialize_darwin_address(c_host, port, darwin_address, code)
        if( code == 1 )then
            file_descriptor = c_socket(af_inet, sock_stream, 0_c_int)
            if( file_descriptor >= 0 )then
                code = c_connect(file_descriptor, c_loc(darwin_address), int(c_sizeof(darwin_address), c_int))
                if( code == 0 ) return
                code = c_close(file_descriptor)
            endif
        endif
        file_descriptor = -1_c_int
        call status%set(status_internal_error, 'could not connect to TCP provider')
    end subroutine connect_tcp

    !> @brief Bind and listen on one numeric IPv4 address and port.
    subroutine listen_tcp( host, port, file_descriptor, status )
        character(len=*), intent(in) :: host
        integer, intent(in)          :: port
        integer(c_int), intent(out)  :: file_descriptor
        type(chempeslib_status_t), intent(inout)    :: status
        character(kind=c_char), allocatable, target :: c_host(:)
        type(sockaddr_in_linux), target            :: linux_address
        type(sockaddr_in_darwin), target           :: darwin_address
        integer        :: character_index
        integer(c_int) :: code
        file_descriptor = -1_c_int
        if( status%failed() ) return
        call validate_endpoint(host, port, c_host, status)
        if( status%failed() ) return
        do character_index = 1, len_trim(host)
            c_host(character_index) = host(character_index:character_index)
        enddo
        call initialize_linux_address(c_host, port, linux_address, code)
        if( code == 1 )then
            file_descriptor = c_socket(af_inet, sock_stream, 0_c_int)
            if( file_descriptor >= 0 )then
                code = c_bind(file_descriptor, c_loc(linux_address), int(c_sizeof(linux_address), c_int))
                if( code == 0 )then
                    code = c_listen(file_descriptor, 16_c_int)
                    if( code == 0 ) return
                endif
                code = c_close(file_descriptor)
            endif
        endif
        call initialize_darwin_address(c_host, port, darwin_address, code)
        if( code == 1 )then
            file_descriptor = c_socket(af_inet, sock_stream, 0_c_int)
            if( file_descriptor >= 0 )then
                code = c_bind(file_descriptor, c_loc(darwin_address), int(c_sizeof(darwin_address), c_int))
                if( code == 0 )then
                    code = c_listen(file_descriptor, 16_c_int)
                    if( code == 0 ) return
                endif
                code = c_close(file_descriptor)
            endif
        endif
        file_descriptor = -1_c_int
        call status%set(status_internal_error, 'could not bind TCP provider')
    end subroutine listen_tcp

    !> @brief Accept one client from a listening TCP socket.
    subroutine accept_tcp( listener_descriptor, client_descriptor, status )
        integer(c_int), intent(in)  :: listener_descriptor
        integer(c_int), intent(out) :: client_descriptor
        type(chempeslib_status_t), intent(inout) :: status
        if( status%failed() ) return
        client_descriptor = c_accept(listener_descriptor, c_null_ptr, c_null_ptr)
        if( client_descriptor < 0 ) call status%set(status_internal_error, 'could not accept TCP client')
    end subroutine accept_tcp

    !> @brief Close an open POSIX socket descriptor.
    subroutine close_socket( file_descriptor )
        integer(c_int), intent(inout) :: file_descriptor
        integer(c_int)                :: code
        if( file_descriptor >= 0 ) code = c_close(file_descriptor)
        file_descriptor = -1_c_int
    end subroutine close_socket

    !> @brief Send one length-prefixed UTF-8 JSON message.
    subroutine send_message( file_descriptor, message, status )
        integer(c_int), intent(in)   :: file_descriptor
        character(len=*), intent(in) :: message
        type(chempeslib_status_t), intent(inout) :: status
        integer(int8), allocatable, target :: header(:), payload(:)
        integer(int64)                     :: message_size
        integer                            :: byte_index
        if( status%failed() ) return
        message_size = len(message, kind=int64)
        if( message_size > max_message_bytes )then
            call status%set(status_invalid_input, 'outgoing socket message exceeds protocol limit')
            return
        endif
        allocate(header(8), payload(message_size))
        do byte_index = 1, 8
            header(byte_index) = signed_byte(int(iand(shiftr(message_size, 8*(8-byte_index)), 255_int64)))
        enddo
        do byte_index = 1, int(message_size)
            payload(byte_index) = signed_byte(iachar(message(byte_index:byte_index)))
        enddo
        call send_all(file_descriptor, header, status)
        call send_all(file_descriptor, payload, status)
    end subroutine send_message

    !> @brief Receive one length-prefixed UTF-8 JSON message.
    subroutine receive_message( file_descriptor, message, status )
        integer(c_int), intent(in)                 :: file_descriptor
        character(len=:), allocatable, intent(out) :: message
        type(chempeslib_status_t), intent(inout)     :: status
        integer(int8), allocatable, target :: header(:), payload(:)
        integer(int64)                     :: message_size
        integer                            :: byte_index
        if( status%failed() ) return
        allocate(header(8))
        call receive_all(file_descriptor, header, status)
        if( status%failed() ) return
        message_size = 0_int64
        do byte_index = 1, 8
            message_size = ior(shiftl(message_size, 8), int(unsigned_byte(header(byte_index)), int64))
        enddo
        if( message_size < 0 .or. message_size > max_message_bytes )then
            call status%set(status_invalid_input, 'incoming socket message exceeds protocol limit')
            return
        endif
        allocate(payload(message_size))
        call receive_all(file_descriptor, payload, status)
        if( status%failed() ) return
        allocate(character(len=message_size) :: message)
        do byte_index = 1, int(message_size)
            message(byte_index:byte_index) = achar(unsigned_byte(payload(byte_index)))
        enddo
    end subroutine receive_message

    !> @brief Encode binary64 values as big-endian RFC 4648 base64.
    function encode_real64_array( values ) result(encoded)
        real(real64), intent(in)      :: values(:)
        character(len=:), allocatable :: encoded
        integer(int8), allocatable    :: bytes(:)
        integer(int64)                :: bits
        integer                       :: byte_index, value_index
        allocate(bytes(8*size(values)))
        do value_index = 1, size(values)
            bits = transfer(values(value_index), bits)
            do byte_index = 1, 8
                bytes(8*(value_index-1)+byte_index) = signed_byte(int(iand(shiftr(bits, 8*(8-byte_index)), 255_int64)))
            enddo
        enddo
        encoded = encode_base64(bytes)
    end function encode_real64_array

    !> @brief Decode big-endian RFC 4648 base64 into binary64 values.
    subroutine decode_real64_array( encoded, values, status )
        character(len=*), intent(in)           :: encoded
        real(real64), allocatable, intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout)      :: status
        integer(int8), allocatable :: bytes(:)
        integer(int64)             :: bits
        integer                    :: byte_index, value_index
        call decode_base64(encoded, bytes, status)
        if( status%failed() ) return
        if( mod(size(bytes), 8) /= 0 )then
            call status%set(status_invalid_input, 'socket array does not contain binary64 values')
            return
        endif
        allocate(values(size(bytes)/8))
        do value_index = 1, size(values)
            bits = 0_int64
            do byte_index = 1, 8
                bits = ior(shiftl(bits, 8), int(unsigned_byte(bytes(8*(value_index-1)+byte_index)), int64))
            enddo
            values(value_index) = transfer(bits, values(value_index))
        enddo
    end subroutine decode_real64_array

    !> @brief Validate and allocate a null-terminated numeric IPv4 address.
    subroutine validate_endpoint( host, port, c_host, status )
        character(len=*), intent(in)                             :: host
        integer, intent(in)                                      :: port
        character(kind=c_char), allocatable, target, intent(out) :: c_host(:)
        type(chempeslib_status_t), intent(inout)                 :: status
        if( len_trim(host) == 0 )then
            call status%set(status_invalid_input, 'TCP host must not be empty')
        elseif( port <= 0 .or. port > 65535 )then
            call status%set(status_invalid_input, 'TCP port must be between 1 and 65535')
        else
            allocate(c_host(len_trim(host)+1))
            c_host = c_null_character()
        endif
    end subroutine validate_endpoint

    !> @brief Populate the Linux/BSD-compatible IPv4 address representation.
    subroutine initialize_linux_address( c_host, port, address, code )
        character(kind=c_char), intent(in), target :: c_host(:)
        integer, intent(in)                        :: port
        type(sockaddr_in_linux), intent(out), target :: address
        integer(c_int), intent(out) :: code
        address%sin_family = int(af_inet, c_int16_t)
        address%sin_port   = c_htons(int(port, c_int16_t))
        address%sin_addr   = 0_c_int32_t
        address%sin_zero   = 0_c_signed_char
        code               = c_inet_pton(af_inet, c_loc(c_host(1)), c_loc(address%sin_addr))
    end subroutine initialize_linux_address

    !> @brief Populate the Darwin IPv4 address representation.
    subroutine initialize_darwin_address( c_host, port, address, code )
        character(kind=c_char), intent(in), target :: c_host(:)
        integer, intent(in)                        :: port
        type(sockaddr_in_darwin), intent(out), target :: address
        integer(c_int), intent(out) :: code
        address%sin_len    = int(c_sizeof(address), c_signed_char)
        address%sin_family = int(af_inet, c_signed_char)
        address%sin_port   = c_htons(int(port, c_int16_t))
        address%sin_addr   = 0_c_int32_t
        address%sin_zero   = 0_c_signed_char
        code               = c_inet_pton(af_inet, c_loc(c_host(1)), c_loc(address%sin_addr))
    end subroutine initialize_darwin_address

    !> @brief Send every byte in a buffer despite partial POSIX writes.
    subroutine send_all( file_descriptor, bytes, status )
        integer(c_int), intent(in)        :: file_descriptor
        integer(int8), intent(in), target :: bytes(:)
        type(chempeslib_status_t), intent(inout) :: status
        integer(c_intptr_t) :: sent
        integer             :: offset
        offset = 1
        do while( offset <= size(bytes) )
            sent = c_send(file_descriptor, c_loc(bytes(offset)), int(size(bytes)-offset+1, c_size_t), 0_c_int)
            if( sent <= 0 )then
                call status%set(status_internal_error, 'socket closed while sending a message')
                return
            endif
            offset = offset+int(sent)
        enddo
    end subroutine send_all

    !> @brief Receive exactly the requested number of bytes.
    subroutine receive_all( file_descriptor, bytes, status )
        integer(c_int), intent(in)         :: file_descriptor
        integer(int8), intent(out), target :: bytes(:)
        type(chempeslib_status_t), intent(inout) :: status
        integer(c_intptr_t) :: received
        integer             :: offset
        offset = 1
        do while( offset <= size(bytes) )
            received = c_recv(file_descriptor, c_loc(bytes(offset)), int(size(bytes)-offset+1, c_size_t), 0_c_int)
            if( received <= 0 )then
                call status%set(status_internal_error, 'socket closed while receiving a message')
                return
            endif
            offset = offset+int(received)
        enddo
    end subroutine receive_all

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
            encoded(output_index:output_index) = base64_table(shiftr(first, 2)+1:shiftr(first, 2)+1)
            encoded(output_index+1:output_index+1) = base64_table( iand(shiftl(first, 4), 63)+shiftr(second, 4)+ &
                & 1: iand(shiftl(first, 4), 63)+shiftr(second, 4)+1)
            if( byte_index+1 <= size(bytes) )then
                encoded(output_index+2:output_index+2) = base64_table( iand(shiftl(second, 2), 63)+shiftr(third, 6)+ &
                    & 1: iand(shiftl(second, 2), 63)+shiftr(third, 6)+1)
            else
                encoded(output_index+2:output_index+2) = '='
            endif
            if( byte_index+2 <= size(bytes) )then
                encoded(output_index+3:output_index+3) = base64_table(iand(third, 63)+1:iand(third, 63)+1)
            else
                encoded(output_index+3:output_index+3) = '='
            endif
            output_index = output_index+4
        enddo
    end function encode_base64

    !> @brief Decode an RFC 4648 base64 string into bytes.
    subroutine decode_base64( encoded, bytes, status )
        character(len=*), intent(in)            :: encoded
        integer(int8), allocatable, intent(out) :: bytes(:)
        type(chempeslib_status_t), intent(inout)      :: status
        integer :: byte_count, input_index, output_index, padding
        integer :: sextet(4), triple(3)
        if( mod(len(encoded), 4) /= 0 )then
            call status%set(status_invalid_input, 'socket array base64 length is invalid')
            return
        endif
        padding = 0
        if( len(encoded) > 0 .and. encoded(len(encoded):len(encoded)) == '=' ) padding = padding+1
        if( len(encoded) > 1 .and. encoded(len(encoded)-1:len(encoded)-1) == '=' ) padding = padding+1
        byte_count = 3*(len(encoded)/4)-padding
        allocate(bytes(byte_count))
        output_index = 1
        do input_index = 1, len(encoded), 4
            call decode_sextet(encoded(input_index:input_index+3), sextet, status)
            if( status%failed() ) return
            triple(1) = shiftl(sextet(1), 2)+shiftr(sextet(2), 4)
            triple(2) = iand(shiftl(sextet(2), 4), 255)+shiftr(sextet(3), 2)
            triple(3) = iand(shiftl(sextet(3), 6), 255)+sextet(4)
            if( output_index <= byte_count ) bytes(output_index) = signed_byte(triple(1))
            if( output_index+1 <= byte_count ) bytes(output_index+1) = signed_byte(triple(2))
            if( output_index+2 <= byte_count ) bytes(output_index+2) = signed_byte(triple(3))
            output_index = output_index+3
        enddo
    end subroutine decode_base64

    !> @brief Decode four base64 characters into their six-bit values.
    subroutine decode_sextet( text, sextet, status )
        character(len=4), intent(in) :: text
        integer, intent(out)         :: sextet(4)
        type(chempeslib_status_t), intent(inout)   :: status
        integer :: index_value
        do index_value = 1, 4
            if( text(index_value:index_value) == '=' )then
                sextet(index_value) = 0
            else
                sextet(index_value) = index(base64_table, text(index_value:index_value))-1
                if( sextet(index_value) < 0 )then
                    call status%set(status_invalid_input, 'socket array contains invalid base64')
                    return
                endif
            endif
        enddo
    end subroutine decode_sextet

    !> @brief Return the null byte used to terminate a C string.
    pure function c_null_character( ) result(value)
        character(kind=c_char) :: value
        value = achar(0, kind=c_char)
    end function c_null_character

    !> @brief Convert an unsigned byte value to signed int8 storage.
    pure function signed_byte( value ) result(byte)
        integer, intent(in) :: value
        integer(int8)       :: byte
        if( value > 127 )then
            byte = int(value-256, int8)
        else
            byte = int(value, int8)
        endif
    end function signed_byte

    !> @brief Convert signed int8 storage to a value from zero through 255.
    pure function unsigned_byte( byte ) result(value)
        integer(int8), intent(in) :: byte
        integer                   :: value
        value = int(byte)
        if( value < 0 ) value = value+256
    end function unsigned_byte
end module chempeslib_socket_wire
