!> @brief Define the native Fortran PES provider and generated-registry contract.
module chempeslib_provider_registry
    use chempeslib_contract, only: pes_metadata_t, pes_request_t, pes_result_t
    use chempeslib_kinds,    only: wp
    use chempeslib_status,   only: chempeslib_status_t, status_invalid_input, status_model_unavailable
    implicit none
    private
    public :: pes_provider_evaluator
    public :: pes_provider_t
    abstract interface
        !> @brief Evaluate one geometry through a normalized native PES adapter.
        subroutine pes_provider_evaluator( coordinates, request, result, status )
            import :: chempeslib_status_t, pes_request_t, pes_result_t, wp
            real(wp), intent(in) :: coordinates(:,:)
            type(pes_request_t), intent(in)         :: request
            type(pes_result_t), intent(inout)       :: result
            type(chempeslib_status_t), intent(inout) :: status
        end subroutine pes_provider_evaluator
    end interface
    !> @brief Bind immutable PES metadata to its normalized native evaluator.
    type :: pes_provider_t
    private
    type(pes_metadata_t)                               :: surface_metadata
    procedure(pes_provider_evaluator), pointer, nopass :: surface_evaluator => null()

    contains

    procedure :: bind     => bind_provider
    procedure :: evaluate => evaluate_provider
    procedure :: metadata => provider_metadata
    procedure :: ready    => provider_ready
    end type pes_provider_t

    contains

    !> @brief Bind validated metadata and an evaluator to a native provider.
    subroutine bind_provider( self, metadata, evaluator, status )
        class(pes_provider_t), intent(inout)        :: self
        type(pes_metadata_t), intent(in)            :: metadata
        procedure(pes_provider_evaluator), pointer  :: evaluator
        type(chempeslib_status_t), intent(inout)     :: status
        call metadata%validate(status)
        if( status%failed() ) return
        if( .not. associated(evaluator) )then
            call status%set(status_model_unavailable, 'native PES evaluator is not associated')
            return
        endif
        self%surface_metadata = metadata
        self%surface_evaluator => evaluator
    end subroutine bind_provider

    !> @brief Evaluate a request through the bound native PES adapter.
    subroutine evaluate_provider( self, coordinates, request, result, status )
        class(pes_provider_t), intent(in)           :: self
        real(wp), intent(in) :: coordinates(:,:)
        type(pes_request_t), intent(in)             :: request
        type(pes_result_t), intent(inout)           :: result
        type(chempeslib_status_t), intent(inout)     :: status
        call result%clear()
        if( status%failed() ) return
        if( .not. associated(self%surface_evaluator) )then
            call status%set(status_model_unavailable, 'native PES provider is not bound')
            return
        endif
        call request%validate(self%surface_metadata, status)
        if( status%failed() ) return
        if( any(shape(coordinates) /= [self%surface_metadata%atom_count(), 3]) )then
            call status%set(status_invalid_input, 'coordinates do not match native PES metadata')
            return
        endif
        call self%surface_evaluator(coordinates, request, result, status)
        if( status%failed() ) return
        call result%validate(self%surface_metadata, request, status)
    end subroutine evaluate_provider

    !> @brief Return a copy of the immutable metadata for the bound PES.
    function provider_metadata( self ) result(metadata)
        class(pes_provider_t), intent(in) :: self
        type(pes_metadata_t)              :: metadata
        metadata = self%surface_metadata
    end function provider_metadata

    !> @brief Report whether the provider owns an associated evaluator.
    logical function provider_ready( self )
        class(pes_provider_t), intent(in) :: self
        provider_ready = associated(self%surface_evaluator)
    end function provider_ready
end module chempeslib_provider_registry
