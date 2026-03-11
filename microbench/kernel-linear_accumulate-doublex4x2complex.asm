0000000000402c10 <void linear_accumulate<UpperTriangularArrayRowMajor<std::complex<SuperSIMD<double __vector(4), 2u> >,
  402c10:	c5 fd 28 2f          	vmovapd (%rdi),%ymm5
  402c14:	c5 fd 28 47 20       	vmovapd 0x20(%rdi),%ymm0
  402c19:	c5 fd 28 67 40       	vmovapd 0x40(%rdi),%ymm4
  402c1e:	c5 d5 58 ed          	vaddpd %ymm5,%ymm5,%ymm5
  402c22:	c5 fd 28 5f 60       	vmovapd 0x60(%rdi),%ymm3
  402c27:	48 8d 79 02          	lea    0x2(%rcx),%rdi
  402c2b:	48 83 c1 01          	add    $0x1,%rcx
  402c2f:	48 0f af f9          	imul   %rcx,%rdi
  402c33:	c5 fd 28 16          	vmovapd (%rsi),%ymm2
  402c37:	c5 fd 58 c0          	vaddpd %ymm0,%ymm0,%ymm0
  402c3b:	c5 fd 28 4e 20       	vmovapd 0x20(%rsi),%ymm1
  402c40:	c5 dd 58 e4          	vaddpd %ymm4,%ymm4,%ymm4
  402c44:	48 8b 32             	mov    (%rdx),%rsi
  402c47:	c5 ed 58 d2          	vaddpd %ymm2,%ymm2,%ymm2
  402c4b:	c5 f5 58 c9          	vaddpd %ymm1,%ymm1,%ymm1
  402c4f:	c5 e5 58 db          	vaddpd %ymm3,%ymm3,%ymm3
  402c53:	48 d1 ef             	shr    %rdi
  402c56:	48 c1 e7 07          	shl    $0x7,%rdi
  402c5a:	48 01 f7             	add    %rsi,%rdi
  402c5d:	48 39 f7             	cmp    %rsi,%rdi
  402c60:	74 56                	je     402cb8 <void linear_accumulate<
  402c62:	48 8d 4e 40          	lea    0x40(%rsi),%rcx
  402c66:	48 89 f0             	mov    %rsi,%rax
  402c69:	c5 dd 59 e2          	vmulpd %ymm2,%ymm4,%ymm4
  402c6d:	c5 e5 59 d9          	vmulpd %ymm1,%ymm3,%ymm3
  402c71:	c5 d5 59 d2          	vmulpd %ymm2,%ymm5,%ymm2
  402c75:	c5 fd 59 c9          	vmulpd %ymm1,%ymm0,%ymm1
  402c79:	0f 1f 80 00 00 00 00 	nopl   0x0(%rax)
  402c80:	c5 ed 58 00          	vaddpd (%rax),%ymm2,%ymm0
  402c84:	48 89 c2             	mov    %rax,%rdx
  402c87:	48 83 e8 80          	sub    $0xffffffffffffff80,%rax
  402c8b:	48 29 f2             	sub    %rsi,%rdx
  402c8e:	c5 fd 29 40 80       	vmovapd %ymm0,-0x80(%rax)
  402c93:	c5 f5 58 40 a0       	vaddpd -0x60(%rax),%ymm1,%ymm0
  402c98:	c5 fd 29 40 a0       	vmovapd %ymm0,-0x60(%rax)
  402c9d:	48 39 c7             	cmp    %rax,%rdi
  402ca0:	c5 dd 58 04 0a       	vaddpd (%rdx,%rcx,1),%ymm4,%ymm0
  402ca5:	c5 fd 29 04 0a       	vmovapd %ymm0,(%rdx,%rcx,1)
  402caa:	c5 e5 58 44 0a 20    	vaddpd 0x20(%rdx,%rcx,1),%ymm3,%ymm0
  402cb0:	c5 fd 29 44 0a 20    	vmovapd %ymm0,0x20(%rdx,%rcx,1)
  402cb6:	75 c8                	jne    402c80 <void linear_accumulate<
  402cb8:	c5 f8 77             	vzeroupper 
  402cbb:	c3                   	retq   
  402cbc:	0f 1f 40 00          	nopl   0x0(%rax)

