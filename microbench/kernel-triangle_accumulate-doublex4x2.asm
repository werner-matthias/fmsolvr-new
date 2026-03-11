0000000000402c50 <void triangle_accumulate<UpperTriangularArrayRowMajor<std::complex<SuperSIMD<double __vector(4), 2u> >,
  402c50:	c5 fd 28 27          	vmovapd (%rdi),%ymm4
  402c54:	45 31 c0             	xor    %r8d,%r8d
  402c57:	41 b9 02 00 00 00    	mov    $0x2,%r9d
  402c5d:	c5 fd 28 5f 20       	vmovapd 0x20(%rdi),%ymm3
  402c62:	c5 fd 28 57 40       	vmovapd 0x40(%rdi),%ymm2
  402c67:	c5 dd 58 e4          	vaddpd %ymm4,%ymm4,%ymm4
  402c6b:	c5 fd 28 4f 60       	vmovapd 0x60(%rdi),%ymm1
  402c70:	c5 e5 58 db          	vaddpd %ymm3,%ymm3,%ymm3
  402c74:	c5 fd 28 2e          	vmovapd (%rsi),%ymm5
  402c78:	c5 ed 58 d2          	vaddpd %ymm2,%ymm2,%ymm2
  402c7c:	c5 fd 28 46 20       	vmovapd 0x20(%rsi),%ymm0
  402c81:	c5 f5 58 c9          	vaddpd %ymm1,%ymm1,%ymm1
  402c85:	4c 8b 52 10          	mov    0x10(%rdx),%r10
  402c89:	c5 d5 58 ed          	vaddpd %ymm5,%ymm5,%ymm5
  402c8d:	c5 fd 58 c0          	vaddpd %ymm0,%ymm0,%ymm0
  402c91:	48 8b 3a             	mov    (%rdx),%rdi
  402c94:	c5 ed 59 d5          	vmulpd %ymm5,%ymm2,%ymm2
  402c98:	c5 dd 59 e5          	vmulpd %ymm5,%ymm4,%ymm4
  402c9c:	4d 01 d2             	add    %r10,%r10
  402c9f:	48 85 c9             	test   %rcx,%rcx
  402ca2:	c5 f5 59 c8          	vmulpd %ymm0,%ymm1,%ymm1
  402ca6:	c5 e5 59 d8          	vmulpd %ymm0,%ymm3,%ymm3
  402caa:	0f 84 d7 00 00 00    	je     402d87 <void triangle_accumulate<
  402cb0:	4c 89 d0             	mov    %r10,%rax
  402cb3:	4c 89 ca             	mov    %r9,%rdx
  402cb6:	4c 29 c0             	sub    %r8,%rax
  402cb9:	48 83 c0 01          	add    $0x1,%rax
  402cbd:	49 0f af c0          	imul   %r8,%rax
  402cc1:	48 89 c6             	mov    %rax,%rsi
  402cc4:	48 c1 ee 3f          	shr    $0x3f,%rsi
  402cc8:	48 01 c6             	add    %rax,%rsi
  402ccb:	48 d1 fe             	sar    %rsi
  402cce:	49 8d 04 30          	lea    (%r8,%rsi,1),%rax
  402cd2:	49 83 c0 01          	add    $0x1,%r8
  402cd6:	48 c1 e0 07          	shl    $0x7,%rax
  402cda:	48 01 f8             	add    %rdi,%rax
  402cdd:	c5 dd 58 00          	vaddpd (%rax),%ymm4,%ymm0
  402ce1:	c5 fd 29 00          	vmovapd %ymm0,(%rax)
  402ce5:	c5 e5 58 40 20       	vaddpd 0x20(%rax),%ymm3,%ymm0
  402cea:	c5 fd 29 40 20       	vmovapd %ymm0,0x20(%rax)
  402cef:	c5 ed 58 40 40       	vaddpd 0x40(%rax),%ymm2,%ymm0
  402cf4:	c5 fd 29 40 40       	vmovapd %ymm0,0x40(%rax)
  402cf9:	c5 f5 58 40 60       	vaddpd 0x60(%rax),%ymm1,%ymm0
  402cfe:	c5 fd 29 40 60       	vmovapd %ymm0,0x60(%rax)
  402d03:	49 8d 04 30          	lea    (%r8,%rsi,1),%rax
  402d07:	48 c1 e0 07          	shl    $0x7,%rax
  402d0b:	48 01 f8             	add    %rdi,%rax
  402d0e:	4c 39 c9             	cmp    %r9,%rcx
  402d11:	c5 dd 58 00          	vaddpd (%rax),%ymm4,%ymm0
  402d15:	c5 fd 29 00          	vmovapd %ymm0,(%rax)
  402d19:	c5 e5 58 40 20       	vaddpd 0x20(%rax),%ymm3,%ymm0
  402d1e:	c5 fd 29 40 20       	vmovapd %ymm0,0x20(%rax)
  402d23:	c5 ed 58 40 40       	vaddpd 0x40(%rax),%ymm2,%ymm0
  402d28:	c5 fd 29 40 40       	vmovapd %ymm0,0x40(%rax)
  402d2d:	c5 f5 58 40 60       	vaddpd 0x60(%rax),%ymm1,%ymm0
  402d32:	c5 fd 29 40 60       	vmovapd %ymm0,0x60(%rax)
  402d37:	72 41                	jb     402d7a <void triangle_accumulate<
  402d39:	0f 1f 80 00 00 00 00 	nopl   0x0(%rax)

  402d40:	48 8d 04 32          	lea    (%rdx,%rsi,1),%rax
  402d44:	48 83 c2 01          	add    $0x1,%rdx
  402d48:	48 c1 e0 07          	shl    $0x7,%rax
  402d4c:	48 01 f8             	add    %rdi,%rax
  402d4f:	48 39 d1             	cmp    %rdx,%rcx
  402d52:	c5 dd 58 00          	vaddpd (%rax),%ymm4,%ymm0
  402d56:	c5 fd 29 00          	vmovapd %ymm0,(%rax)
  402d5a:	c5 e5 58 40 20       	vaddpd 0x20(%rax),%ymm3,%ymm0
  402d5f:	c5 fd 29 40 20       	vmovapd %ymm0,0x20(%rax)
  402d64:	c5 ed 58 40 40       	vaddpd 0x40(%rax),%ymm2,%ymm0
  402d69:	c5 fd 29 40 40       	vmovapd %ymm0,0x40(%rax)
  402d6e:	c5 f5 58 40 60       	vaddpd 0x60(%rax),%ymm1,%ymm0
  402d73:	c5 fd 29 40 60       	vmovapd %ymm0,0x60(%rax)
  402d78:	73 c6                	jae    402d40 <void triangle_accumulate<
  402d7a:	49 83 c1 01          	add    $0x1,%r9
  402d7e:	49 39 c8             	cmp    %rcx,%r8
  402d81:	0f 85 29 ff ff ff    	jne    402cb0 <void triangle_accumulate<
  402d87:	49 29 ca             	sub    %rcx,%r10
  402d8a:	49 8d 42 01          	lea    0x1(%r10),%rax
  402d8e:	48 0f af c1          	imul   %rcx,%rax
  402d92:	48 89 c2             	mov    %rax,%rdx
  402d95:	48 c1 ea 3f          	shr    $0x3f,%rdx
  402d99:	48 01 d0             	add    %rdx,%rax
  402d9c:	48 d1 f8             	sar    %rax
  402d9f:	48 01 c1             	add    %rax,%rcx
  402da2:	48 c1 e1 07          	shl    $0x7,%rcx
  402da6:	48 01 cf             	add    %rcx,%rdi
  402da9:	c5 dd 58 27          	vaddpd (%rdi),%ymm4,%ymm4
  402dad:	c5 e5 58 5f 20       	vaddpd 0x20(%rdi),%ymm3,%ymm3
  402db2:	c5 ed 58 57 40       	vaddpd 0x40(%rdi),%ymm2,%ymm2
  402db7:	c5 f5 58 4f 60       	vaddpd 0x60(%rdi),%ymm1,%ymm1
  402dbc:	c5 fd 29 27          	vmovapd %ymm4,(%rdi)
  402dc0:	c5 fd 29 5f 20       	vmovapd %ymm3,0x20(%rdi)
  402dc5:	c5 fd 29 57 40       	vmovapd %ymm2,0x40(%rdi)
  402dca:	c5 fd 29 4f 60       	vmovapd %ymm1,0x60(%rdi)
  402dcf:	c5 f8 77             	vzeroupper 
  402dd2:	c3                   	retq   
  402dd3:	66 2e 0f 1f 84 00 00 	nopw   %cs:0x0(%rax,%rax,1)
  402dda:	00 00 00 
  402ddd:	0f 1f 00             	nopl   (%rax)

