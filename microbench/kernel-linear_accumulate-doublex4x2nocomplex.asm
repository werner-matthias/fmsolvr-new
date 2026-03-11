0000000000402ac0 <void linear_accumulate<UpperTriangularArrayRowMajor<SuperSIMD<double __vector(4), 2u>,
  402ac0:	48 8b 02             	mov    (%rdx),%rax
  402ac3:	48 8d 51 02          	lea    0x2(%rcx),%rdx
  402ac7:	48 83 c1 01          	add    $0x1,%rcx
  402acb:	48 0f af d1          	imul   %rcx,%rdx
  402acf:	c5 fd 28 07          	vmovapd (%rdi),%ymm0
  402ad3:	c5 fd 28 16          	vmovapd (%rsi),%ymm2
  402ad7:	c5 fd 28 4e 20       	vmovapd 0x20(%rsi),%ymm1
  402adc:	c5 fd 58 d8          	vaddpd %ymm0,%ymm0,%ymm3
  402ae0:	c5 fd 28 47 20       	vmovapd 0x20(%rdi),%ymm0
  402ae5:	c5 ed 58 d2          	vaddpd %ymm2,%ymm2,%ymm2
  402ae9:	c5 f5 58 c9          	vaddpd %ymm1,%ymm1,%ymm1
  402aed:	48 d1 ea             	shr    %rdx
  402af0:	c5 fd 58 c0          	vaddpd %ymm0,%ymm0,%ymm0
  402af4:	48 c1 e2 06          	shl    $0x6,%rdx
  402af8:	48 01 c2             	add    %rax,%rdx
  402afb:	48 39 c2             	cmp    %rax,%rdx
  402afe:	74 2c                	je     402b2c <void linear_accumulate<
  402b00:	c5 e5 59 d2          	vmulpd %ymm2,%ymm3,%ymm2
  402b04:	c5 fd 59 c9          	vmulpd %ymm1,%ymm0,%ymm1
  402b08:	0f 1f 84 00 00 00 00 	nopl   0x0(%rax,%rax,1)
  402b0f:	00 
  402b10:	c5 ed 58 00          	vaddpd (%rax),%ymm2,%ymm0
  402b14:	48 83 c0 40          	add    $0x40,%rax
  402b18:	c5 fd 29 40 c0       	vmovapd %ymm0,-0x40(%rax)
  402b1d:	c5 f5 58 40 e0       	vaddpd -0x20(%rax),%ymm1,%ymm0
  402b22:	c5 fd 29 40 e0       	vmovapd %ymm0,-0x20(%rax)
  402b27:	48 39 c2             	cmp    %rax,%rdx
  402b2a:	75 e4                	jne    402b10 <void linear_accumulate<
  402b2c:	c5 f8 77             	vzeroupper 
  402b2f:	c3                   	retq   

