#[derive(Clone,Copy,Debug)]
pub struct Memory {pub current:usize,pub peak:usize}
#[cfg(windows)]
pub fn memory()->Option<Memory>{
    use std::ffi::c_void;
    #[repr(C)]
    struct Counters{
        cb:u32,page_fault_count:u32,peak_working_set:usize,working_set:usize,
        quota_peak_paged_pool:usize,quota_paged_pool:usize,
        quota_peak_non_paged_pool:usize,quota_non_paged_pool:usize,
        pagefile:usize,peak_pagefile:usize,
    }
    #[link(name="kernel32")]
    extern "system"{fn GetCurrentProcess()->*mut c_void;}
    #[link(name="psapi")]
    extern "system"{fn GetProcessMemoryInfo(process:*mut c_void,counters:*mut Counters,size:u32)->i32;}
    // Win32 PROCESS_MEMORY_COUNTERS; HANDLE псевдодескриптор не закрывается.
    unsafe{
        let mut c:Counters=std::mem::zeroed();
        c.cb=std::mem::size_of::<Counters>() as u32;
        if GetProcessMemoryInfo(GetCurrentProcess(),&mut c,std::mem::size_of::<Counters>() as u32)==0{return None;}
        Some(Memory{current:c.working_set,peak:c.peak_working_set})
    }
}
#[cfg(not(windows))]
pub fn memory()->Option<Memory>{None}
